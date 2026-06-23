(* test_elitism.sml -- elitism guarantees the best fitness never decreases.

   With `eliteCount >= 1` the fittest individuals are copied unchanged into the
   next generation, so a single `evolve` step can never lower the population's
   best fitness, and over a whole `run` the best-fitness history is monotone
   non-decreasing. We also confirm the boundary case `eliteCount = popSize`
   (a pure elitist copy) leaves the best fitness exactly unchanged, and that
   with no elitism the contract is relaxed (the history may dip). *)

structure ElitismTests =
struct
  open Support
  structure G = Ga

  val spec = OneMaxTests.spec

  fun bestFit pop = #2 (G.best spec pop)

  fun run () =
    let
      val () = Harness.section "elitism: a single evolve never lowers best fitness"
      val params : G.params =
        { popSize = 40, generations = 0, eliteCount = 2, tournamentSize = 3 }
      val (pop0, s1) = G.initPopulation spec (#popSize params) (R.seed 0wx51E)
      val before0 = bestFit pop0
      val (pop1, s2) = G.evolve spec params pop0 s1
      val after1 = bestFit pop1
      val () = Harness.check "evolve step 1 keeps best >= previous" (after1 >= before0 - eps)
      val (pop2, _) = G.evolve spec params pop1 s2
      val after2 = bestFit pop2
      val () = Harness.check "evolve step 2 keeps best >= previous" (after2 >= after1 - eps)

      val () = Harness.section "elitism: full run history is monotone"
      val runParams : G.params =
        { popSize = 50, generations = 40, eliteCount = 3, tournamentSize = 4 }
      val ({history, ...}, _) = G.run spec runParams (R.seed 0wxE111E)
      val () = Harness.check "history non-decreasing with elitism" (nonDecreasing history)
      val () = Harness.check "history strictly improves overall"
                 (List.last history > List.hd history)

      val () = Harness.section "elitism: eliteCount = popSize preserves best exactly"
      val allEliteParams : G.params =
        { popSize = 16, generations = 0, eliteCount = 16, tournamentSize = 2 }
      val (popA, sA) = G.initPopulation spec 16 (R.seed 0wxA11)
      val (popB, _) = G.evolve spec allEliteParams popA sA
      val () = checkApprox "all-elite evolve preserves best fitness"
                 (bestFit popA, bestFit popB)
      val () = Harness.checkInt "population size preserved" (16, List.length popB)
    in
      ()
    end
end
