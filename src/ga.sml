(* ga.sml

   A generic, deterministic genetic algorithm over an arbitrary genome type,
   driven entirely by a seeded `sml-prng` state. See `ga.sig` for the contract.

   The implementation is Basis-library only (plus the vendored PRNG): no
   `ListMergeSort`, no clock, no FFI, no ambient randomness. Ranking uses a
   self-contained stable merge sort so that elite selection and tie-breaking
   are reproducible and identical under MLton and Poly/ML. All `int`s fit well
   within 32 bits for the intended population sizes. *)

structure Ga :> GA where type state = Prng.SplitMix64.state =
struct
  structure R = Prng.SplitMix64

  type state = R.state

  type 'g spec =
    { fitness   : 'g -> real
    , random    : state -> 'g * state
    , crossover : 'g -> 'g -> state -> 'g * state
    , mutate    : 'g -> state -> 'g * state }

  type params =
    { popSize        : int
    , generations    : int
    , eliteCount     : int
    , tournamentSize : int }

  type 'g population = 'g list

  exception Params of string

  (* The knobs one generation uses; `generations` only matters to `run`. *)
  fun checkStep ({ popSize, eliteCount, tournamentSize, ... } : params) =
    if popSize < 1 then raise Params "popSize must be >= 1"
    else if eliteCount < 0 orelse eliteCount > popSize then
      raise Params "eliteCount must be in 0..popSize"
    else if tournamentSize < 1 then raise Params "tournamentSize must be >= 1"
    else ()

  (* ---- ranking ------------------------------------------------------------

     A stable merge sort on `('a * real)` pairs, ordering by fitness
     *descending* with ties broken by the original list position (which the
     stability of the merge preserves). We avoid `ListMergeSort` for
     portability and pin a total, deterministic order. *)

  fun merge cmp (xs, ys) =
    let
      fun loop ([], ys, acc) = List.revAppend (acc, ys)
        | loop (xs, [], acc) = List.revAppend (acc, xs)
        | loop (x :: xs, y :: ys, acc) =
            (* `<>` GREATER keeps `x` first on ties -> stable. *)
            if cmp (x, y) <> GREATER then loop (xs, y :: ys, x :: acc)
            else loop (x :: xs, ys, y :: acc)
    in
      loop (xs, ys, [])
    end

  fun stableSort cmp xs =
    let
      (* First half / second half: every element of `a` precedes every element
         of `b`, which the left-biased merge needs to be stable. *)
      fun split xs =
        let val k = List.length xs div 2
        in (List.take (xs, k), List.drop (xs, k)) end
      fun sort [] = []
        | sort [x] = [x]
        | sort xs =
            let val (a, b) = split xs
            in merge cmp (sort a, sort b) end
    in
      sort xs
    end

  (* `fitter (a, b)`: is fitness `a` strictly better than `b`? NaN ranks below
     every number, negative infinity included, so this is a strict weak order. *)
  fun fitter (a : real, b : real) =
    a > b orelse (Real.isNan b andalso not (Real.isNan a))

  (* Order by fitness descending. Equal fitness compares EQUAL so the stable
     merge keeps earlier elements first. *)
  fun byFitnessDesc ((_, fa), (_, fb)) =
    if fitter (fa, fb) then LESS else if fitter (fb, fa) then GREATER else EQUAL

  (* Pair each genome with its fitness, preserving order. *)
  fun scored (spec : 'g spec) pop =
    List.map (fn g => (g, #fitness spec g)) pop

  (* ---- public helpers ----------------------------------------------------- *)

  fun best (spec : 'g spec) pop =
    case pop of
      [] => raise Empty
    | g0 :: rest =>
        let
          val f0 = #fitness spec g0
          val (bg, bf) =
            List.foldl
              (fn (x, (bestG, bestF)) =>
                 let val fx = #fitness spec x
                 in if fitter (fx, bestF) then (x, fx) else (bestG, bestF) end)
              (g0, f0) rest
        in
          (bg, bf)
        end

  fun initPopulation (spec : 'g spec) n s =
    let
      fun loop (0, acc, s) = (List.rev acc, s)
        | loop (k, acc, s) =
            let val (g, s') = #random spec s
            in loop (k - 1, g :: acc, s') end
    in
      if n < 0 then raise Domain else loop (n, [], s)
    end

  (* ---- selection ----------------------------------------------------------

     Tournament selection: sample `k` competitors uniformly with replacement
     from `arr` (size n) and return the fittest, ties toward the earlier
     sampled competitor. *)

  fun tournament (spec : 'g spec) (arr, fitArr, n) k s =
    let
      fun pick s =
        let val (i, s') = R.intRange (0, n - 1) s
        in (i, s') end
      fun loop (0, bestI, bestF, s) = (Array.sub (arr, bestI), s)
        | loop (m, bestI, bestF, s) =
            let
              val (i, s') = pick s
              val fi = Array.sub (fitArr, i)
            in
              if fitter (fi, bestF) then loop (m - 1, i, fi, s')
              else loop (m - 1, bestI, bestF, s')
            end
      val (i0, s1) = pick s
    in
      if k <= 1 then (Array.sub (arr, i0), s1)
      else loop (k - 1, i0, Array.sub (fitArr, i0), s1)
    end

  (* ---- one generation ----------------------------------------------------- *)

  fun evolve (spec : 'g spec) (params : params) pop s =
    let
      val { popSize, eliteCount, tournamentSize, ... } = params
      val () = checkStep params
      val () = if List.null pop then raise Params "empty population" else ()
      val arr = Array.fromList pop
      val n = Array.length arr
      val fitArr = Array.tabulate (n, fn i => #fitness spec (Array.sub (arr, i)))

      (* elites: the `eliteCount` fittest genomes, in descending-fitness order
         with stable tie-breaking by original index. *)
      val indexed = List.tabulate (n, fn i => (i, Array.sub (fitArr, i)))
      val ranked = stableSort byFitnessDesc indexed
      val elites =
        List.map (fn (i, _) => Array.sub (arr, i))
          (List.take (ranked, Int.min (eliteCount, n)))

      val nElite = List.length elites
      val nChildren = popSize - nElite

      (* produce one child: pick two parents by tournament, cross over, mutate. *)
      fun makeChild s =
        let
          val (p1, s1) = tournament spec (arr, fitArr, n) tournamentSize s
          val (p2, s2) = tournament spec (arr, fitArr, n) tournamentSize s1
          val (child, s3) = #crossover spec p1 p2 s2
          val (child', s4) = #mutate spec child s3
        in
          (child', s4)
        end

      fun loop (0, acc, s) = (List.rev acc, s)
        | loop (k, acc, s) =
            let val (c, s') = makeChild s
            in loop (k - 1, c :: acc, s') end

      val (children, s') = loop (nChildren, [], s)
    in
      (elites @ children, s')
    end

  (* ---- full run ----------------------------------------------------------- *)

  fun run (spec : 'g spec) (params : params) s =
    let
      val { popSize, generations, ... } = params
      val () = checkStep params
      val () = if generations < 0 then raise Params "generations must be >= 0" else ()
      val (pop0, s1) = initPopulation spec popSize s

      (* `top` is the best (genome, fitness) seen so far: without elitism the
         final population may have lost it. *)
      fun loop (0, _, top, hist, s) = (top, List.rev hist, s)
        | loop (g, pop, top, hist, s) =
            let
              val (pop', s') = evolve spec params pop s
              val now = best spec pop'
              val top' = if fitter (#2 now, #2 top) then now else top
            in
              loop (g - 1, pop', top', #2 now :: hist, s')
            end

      val top0 = best spec pop0
      val ((bg, bf), history, sN) = loop (generations, pop0, top0, [#2 top0], s1)
    in
      ({ best = bg, bestFitness = bf, history = history }, sN)
    end
end
