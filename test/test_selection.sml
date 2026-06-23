(* test_selection.sml -- tournament selection prefers fitter individuals.

   Selection pressure is the engine of a GA, so we test it in isolation by
   neutering the other operators: with an *identity* crossover (the child is a
   parent copy) and an *identity* mutation, the only force acting between
   generations is tournament selection. Starting from a population that is half
   "good" genomes (high fitness) and half "bad" ones (low fitness), repeated
   evolution should drive the share of good genomes upward. This is a
   statistical assertion with generous slack: we only require that the good
   share strictly increases and that a larger tournament selects at least as
   hard as a smaller one. Determinism still holds (fixed seed), so the test is
   reproducible despite being statistical in spirit. *)

structure SelectionTests =
struct
  open Support
  structure G = Ga

  (* Genome: an int tag, 1 = "good", 0 = "bad". Fitness favours good genomes. *)
  fun fitness g = if g = 1 then 10.0 else 1.0
  fun randomG s = let val (b, s') = R.bool s in (if b then 1 else 0, s') end
  (* identity crossover: keep the first parent. *)
  fun crossover a _ s = (a, s)
  fun mutate g s = (g, s)

  val spec : int G.spec =
    { fitness = fitness, random = randomG, crossover = crossover, mutate = mutate }

  fun goodShare pop =
    Real.fromInt (List.length (List.filter (fn g => g = 1) pop))
    / Real.fromInt (List.length pop)

  (* a fixed starting population: exactly half good, half bad, interleaved. *)
  fun startPop n = List.tabulate (n, fn i => if i mod 2 = 0 then 1 else 0)

  fun evolveN params pop s 0 = (pop, s)
    | evolveN params pop s k =
        let val (pop', s') = G.evolve spec params pop s
        in evolveN params pop' s' (k - 1) end

  fun run () =
    let
      val n = 60
      val pop0 = startPop n
      val () = Harness.section "selection: tournament increases the fit share"
      val () = checkApprox "initial good share = 0.5" (0.5, goodShare pop0)

      (* No elitism here, so selection alone drives the change. *)
      val params : G.params =
        { popSize = n, generations = 0, eliteCount = 0, tournamentSize = 3 }
      val (pop1, s1) = evolveN params pop0 (R.seed 0wx5E1EC7) 1
      val () = Harness.check "good share rises after one generation"
                 (goodShare pop1 > 0.5)
      val (pop3, _) = evolveN params pop0 (R.seed 0wx5E1EC7) 3
      val () = Harness.check "good share keeps rising after three generations"
                 (goodShare pop3 >= goodShare pop1)
      val () = Harness.check "good share is high after three generations"
                 (goodShare pop3 >= 0.75)

      val () = Harness.section "selection: bigger tournaments select harder"
      val smallP : G.params =
        { popSize = n, generations = 0, eliteCount = 0, tournamentSize = 2 }
      val bigP : G.params =
        { popSize = n, generations = 0, eliteCount = 0, tournamentSize = 6 }
      val (popSmall, _) = G.evolve spec smallP pop0 (R.seed 0wxC0FFEE)
      val (popBig, _)   = G.evolve spec bigP   pop0 (R.seed 0wxC0FFEE)
      val () = Harness.check "tournamentSize 6 selects at least as hard as 2"
                 (goodShare popBig >= goodShare popSmall)

      val () = Harness.section "selection: tournamentSize 1 is random (no pressure)"
      (* With size 1 the "tournament" is a single uniform pick, so the expected
         good share stays around 0.5 -- assert it does not collapse to all-good. *)
      val noPressure : G.params =
        { popSize = n, generations = 0, eliteCount = 0, tournamentSize = 1 }
      val (popRnd, _) = G.evolve spec noPressure pop0 (R.seed 0wxD15)
      val () = Harness.check "size-1 selection does not drive to all-good"
                 (goodShare popRnd < 0.95)
    in
      ()
    end
end
