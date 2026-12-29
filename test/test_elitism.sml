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

      (* Genome = index into a fitness table; operators leave genomes alone. *)
      fun table fits : int G.spec =
        { fitness = fn i => List.nth (fits, i), random = fn s => (0, s)
        , crossover = fn a => fn _ => fn s => (a, s), mutate = fn g => fn s => (g, s) }
      fun params (n, g, e, t) : G.params =
        { popSize = n, generations = g, eliteCount = e, tournamentSize = t }
      fun elites fits k =
        List.take (#1 (G.evolve (table fits) (params (List.length fits, 0, k, 1))
                         (List.tabulate (List.length fits, fn i => i)) (R.seed 0wx1)), k)

      val () = Harness.section "elitism: ties keep original order"
      val () = Harness.checkIntList "three tied elites"
                 ([1, 2, 3, 4, 0], elites [1.0, 5.0, 5.0, 5.0, 2.0] 5)
      val () = Harness.checkIntList "single elite is the first of the tie"
                 ([1], elites [1.0, 5.0, 5.0, 5.0, 2.0] 1)
      val () = Harness.checkIntList "all tied"
                 ([0, 1, 2, 3, 4, 5, 6], elites [3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0] 7)

      val () = Harness.section "elitism: NaN fitness ranks last"
      val nan = 0.0 / 0.0
      val () = Harness.checkIntList "NaN below every number"
                 ([3, 0, 2, 4, 1, 5], elites [2.0, nan, 1.0, 3.0, Real.negInf, nan] 6)
      val () = Harness.checkInt "best, NaN first" (1, #1 (G.best (table [nan, 5.0]) [0, 1]))
      val () = Harness.checkInt "best, NaN last" (0, #1 (G.best (table [5.0, nan]) [0, 1]))
      val () = Harness.checkInt "best, NaN against ~inf"
                 (1, #1 (G.best (table [nan, Real.negInf]) [0, 1]))
      val () = Harness.checkInt "best, all NaN" (0, #1 (G.best (table [nan, nan]) [0, 1]))
      val (popT, _) = G.evolve (table [nan, 1.0]) (params (30, 0, 0, 40)) [0, 1] (R.seed 0wx2)
      val () = Harness.check "tournament displaces NaN" (List.all (fn g => g = 1) popT)

      val () = Harness.section "run returns the best genome ever seen"
      val decay : int G.spec =
        { fitness = Real.fromInt, random = fn s => (10, s)
        , crossover = fn a => fn _ => fn s => (a, s), mutate = fn g => fn s => (g - 1, s) }
      val (d, _) = G.run decay (params (1, 2, 0, 1)) (R.seed 0wx3)
      val () = Harness.checkInt "best genome" (10, #best d)
      val () = checkApprox "its fitness" (10.0, #bestFitness d)
      val () = Harness.check "history still per generation"
                 (ListPair.allEq approx ([10.0, 9.0, 8.0], #history d))

      val () = Harness.section "out-of-range parameters raise Params"
      exception Runaway
      fun guarded () : int G.spec =
        let val calls = ref 0
        in { fitness = Real.fromInt, random = fn s => (1, s)
           , crossover = fn a => fn _ => fn s => (a, s)
           , mutate = fn g => fn s =>
               (calls := !calls + 1; if !calls > 100 then raise Runaway else (g, s)) }
        end
      fun runs p = (ignore (G.run (guarded ()) p (R.seed 0wx4)); "ok")
                   handle G.Params _ => "Params" | _ => "other"
      fun evolves p pop = (Int.toString (List.length (#1 (G.evolve (guarded ()) p pop (R.seed 0wx4)))))
                          handle G.Params _ => "Params" | _ => "other"
      val () = Harness.checkString "generations = ~1" ("Params", runs (params (1, ~1, 0, 1)))
      val () = Harness.checkString "generations = 0" ("ok", runs (params (1, 0, 0, 1)))
      val () = Harness.checkString "popSize = 0" ("Params", runs (params (0, 1, 0, 1)))
      val () = Harness.checkString "tournamentSize = 0" ("Params", runs (params (1, 1, 0, 0)))
      val () = Harness.checkString "eliteCount = ~1" ("Params", runs (params (1, 1, ~1, 1)))
      val () = Harness.checkString "evolve: eliteCount > popSize"
                 ("Params", evolves (params (2, 0, 5, 1)) [1, 2, 3, 4, 5, 6])
      val () = Harness.checkString "evolve: eliteCount = popSize, larger input"
                 ("2", evolves (params (2, 0, 2, 1)) [1, 2, 3, 4, 5, 6])
      val () = Harness.checkString "evolve: empty population" ("Params", evolves (params (2, 0, 0, 1)) [])
    in
      ()
    end
end
