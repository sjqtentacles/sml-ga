(* test_onemax.sml -- OneMax: maximize the number of 1-bits in a bitstring.

   OneMax is the canonical GA sanity problem: a genome is a fixed-length list of
   bits and fitness is simply the count of `true` bits, so the unique optimum is
   the all-ones string with fitness = length. Every stochastic operator threads
   the PRNG state from the vendored sml-prng, so the search is fully seeded.

   We assert that the GA (a) improves monotonically thanks to elitism, and
   (b) gets to (or very near) the optimum within enough generations. *)

structure OneMaxTests =
struct
  open Support
  structure G = Ga

  val len = 24

  (* fitness: number of 1-bits. *)
  fun fitness (bits : bool list) =
    Real.fromInt (List.foldl (fn (b, n) => if b then n + 1 else n) 0 bits)

  (* random: a fresh bitstring of `len` independent fair bits. *)
  fun random s =
    let
      fun loop (0, acc, s) = (acc, s)
        | loop (k, acc, s) =
            let val (b, s') = R.bool s in loop (k - 1, b :: acc, s') end
    in
      loop (len, [], s)
    end

  (* crossover: single-point. Sample a cut in [1, len-1] and splice. *)
  fun crossover a b s =
    let
      val (cut, s') = R.intRange (1, len - 1) s
      fun take (_, [], acc) = List.rev acc
        | take (0, _, acc) = List.rev acc
        | take (n, x :: xs, acc) = take (n - 1, xs, x :: acc)
      fun drop (0, xs) = xs
        | drop (_, []) = []
        | drop (n, _ :: xs) = drop (n - 1, xs)
      val child = take (cut, a, []) @ drop (cut, b)
    in
      (child, s')
    end

  (* mutate: flip each bit with probability 1/len (one expected flip). *)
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
    { popSize = 60, generations = 80, eliteCount = 2, tournamentSize = 4 }

  fun run () =
    let
      val () = Harness.section "onemax: fitness counts 1-bits"
      val () = checkApprox "all-zeros fitness 0" (0.0, fitness (List.tabulate (len, fn _ => false)))
      val () = checkApprox "all-ones fitness len" (Real.fromInt len, fitness (List.tabulate (len, fn _ => true)))

      val s0 = R.seed 0wx0A11A5
      val ({best = bestG, bestFitness, history}, _) = G.run spec params s0

      val () = Harness.section "onemax: search behaviour"
      val () = Harness.checkInt "history has generations+1 entries"
                 (#generations params + 1, List.length history)

      (* monotone non-decreasing best fitness (elitism guarantees this). *)
      val () = Harness.check "best-fitness history is non-decreasing" (nonDecreasing history)

      (* the recorded best fitness equals the final history entry and the
         fitness of the returned genome. *)
      val finalH = List.last history
      val () = checkApprox "bestFitness = last history entry" (bestFitness, finalH)
      val () = checkApprox "bestFitness = fitness of returned genome" (bestFitness, fitness bestG)

      (* gets near the optimum: within 2 bits of all-ones after 80 gens. *)
      val () = Harness.check "near optimum (>= len-2 ones)" (bestFitness >= Real.fromInt (len - 2))

      (* improvement over the initial generation. *)
      val first = List.hd history
      val () = Harness.check "improved over initial generation" (finalH > first)
    in
      ()
    end
end
