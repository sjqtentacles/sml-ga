(* demo.sml

   A tour of `sml-ga`: solve OneMax (maximize the number of 1-bits in a
   fixed-length bitstring) with the generic genetic-algorithm driver. ALL
   randomness -- the initial population, tournament selection, the crossover
   cut, and per-bit mutation -- is drawn from a single seeded `sml-prng` state
   threaded through the run, so the output is byte-identical across MLton and
   Poly/ML and reproducible from the seed.

   Build and run with `make example`. *)

structure G = Ga
structure R = Prng.SplitMix64

(* Real formatting that is byte-identical across compilers (fixed decimals;
   always includes a decimal point). *)
fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x
fun line s = print (s ^ "\n")

val len = 32

(* fitness: number of 1-bits (the optimum is `len`). *)
fun fitness (bits : bool list) =
  Real.fromInt (List.foldl (fn (b, n) => if b then n + 1 else n) 0 bits)

fun random s =
  let
    fun loop (0, acc, s) = (acc, s)
      | loop (k, acc, s) =
          let val (b, s') = R.bool s in loop (k - 1, b :: acc, s') end
  in
    loop (len, [], s)
  end

(* single-point crossover at a seeded cut in [1, len-1]. *)
fun crossover a b s =
  let
    val (cut, s') = R.intRange (1, len - 1) s
    fun take (_, [], acc) = List.rev acc
      | take (0, _, acc) = List.rev acc
      | take (n, x :: xs, acc) = take (n - 1, xs, x :: acc)
    fun drop (0, xs) = xs
      | drop (_, []) = []
      | drop (n, _ :: xs) = drop (n - 1, xs)
  in
    (take (cut, a, []) @ drop (cut, b), s')
  end

(* per-bit mutation: flip each bit with probability 1/len. *)
fun mutate bits s =
  let
    val p = 1.0 / Real.fromInt len
    fun loop ([], acc, s) = (List.rev acc, s)
      | loop (b :: bs, acc, s) =
          let val (u, s') = R.real01 s
          in loop (bs, (if u < p then not b else b) :: acc, s') end
  in
    loop (bits, [], s)
  end

val spec : bool list G.spec =
  { fitness = fitness, random = random, crossover = crossover, mutate = mutate }

val params : G.params =
  { popSize = 50, generations = 60, eliteCount = 2, tournamentSize = 4 }

fun bitsToString bits =
  String.implode (List.map (fn b => if b then #"1" else #"0") bits)

val () = line "=== sml-ga demo (OneMax) ======================================"
val () = line ""
val () = line ("Maximize the number of 1-bits in a " ^ Int.toString len ^ "-bit string.")
val () = line ("  popSize = " ^ Int.toString (#popSize params)
               ^ ", generations = " ^ Int.toString (#generations params)
               ^ ", eliteCount = " ^ Int.toString (#eliteCount params)
               ^ ", tournamentSize = " ^ Int.toString (#tournamentSize params))
val () = line ("  optimum fitness = " ^ fmt 1 (Real.fromInt len)
               ^ " (the all-ones string)")
val () = line ""

val seed = 0wx5EED : Word64.word
val ({best = bestG, bestFitness, history}, _) = G.run spec params (R.seed seed)

val () = line ("Seed 0x5EED. Best-fitness history (initial + each generation):")
val () =
  let
    (* print the history compactly: 10 values per row. *)
    fun rows (xs, n) =
      if List.null xs then ()
      else
        let
          fun take (0, xs, acc) = (List.rev acc, xs)
            | take (_, [], acc) = (List.rev acc, [])
            | take (k, x :: xs, acc) = take (k - 1, xs, x :: acc)
          val (row, rest) = take (n, xs, [])
        in
          line ("  " ^ String.concatWith " " (List.map (fmt 1) row));
          rows (rest, n)
        end
  in
    rows (history, 10)
  end
val () = line ""

val () = line ("Best genome found:")
val () = line ("  " ^ bitsToString bestG)
val () = line ("  fitness = " ^ fmt 1 bestFitness ^ " / " ^ fmt 1 (Real.fromInt len))
val () = line ""

val () =
  line ("Same seed reproduces the same run: "
        ^ (let val ({bestFitness = f2, ...}, _) = G.run spec params (R.seed seed)
           in if Real.abs (bestFitness - f2) <= 1E~9 then "yes" else "no" end))
val () = line ""
val () = line "==============================================================="
