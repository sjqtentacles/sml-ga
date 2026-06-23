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
      fun split [] = ([], [])
        | split [x] = ([x], [])
        | split (x :: y :: rest) =
            let val (a, b) = split rest in (x :: a, y :: b) end
      fun sort [] = []
        | sort [x] = [x]
        | sort xs =
            let val (a, b) = split xs
            in merge cmp (sort a, sort b) end
    in
      sort xs
    end

  (* Order by fitness descending. Equal fitness compares EQUAL so the stable
     merge keeps earlier elements first. *)
  fun byFitnessDesc ((_, fa), (_, fb)) =
    if fa > fb then LESS else if fa < fb then GREATER else EQUAL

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
                 in if fx > bestF then (x, fx) else (bestG, bestF) end)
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
              if fi > bestF then loop (m - 1, i, fi, s')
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
      val arr = Array.fromList pop
      val n = Array.length arr
      val fitArr = Array.tabulate (n, fn i => #fitness spec (Array.sub (arr, i)))

      (* elites: the `eliteCount` fittest genomes, in descending-fitness order
         with stable tie-breaking by original index. *)
      val indexed = List.tabulate (n, fn i => (i, Array.sub (fitArr, i)))
      val ranked = stableSort byFitnessDesc indexed
      val elites =
        List.map (fn (i, _) => Array.sub (arr, i))
          (List.take (ranked, Int.min (Int.max (eliteCount, 0), n)))

      val nElite = List.length elites
      val nChildren = Int.max (popSize - nElite, 0)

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
      val (pop0, s1) = initPopulation spec popSize s

      fun bestFitOf pop = #2 (best spec pop)

      fun loop (0, pop, hist, s) = (pop, List.rev hist, s)
        | loop (g, pop, hist, s) =
            let
              val (pop', s') = evolve spec params pop s
            in
              loop (g - 1, pop', bestFitOf pop' :: hist, s')
            end

      val (popN, history, sN) = loop (generations, pop0, [bestFitOf pop0], s1)
      val (bg, bf) = best spec popN
    in
      ({ best = bg, bestFitness = bf, history = history }, sN)
    end
end
