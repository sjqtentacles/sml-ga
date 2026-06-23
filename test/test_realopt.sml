(* test_realopt.sml -- maximize a real function on [0,1] genomes.

   A complementary problem with a *known* continuous optimum: a genome is a
   real in [0,1] and fitness is f(x) = 1 - (x - 0.7)^2, maximized at x = 0.7
   with value 1.0. Random genomes are uniform in [0,1] (via real01); crossover
   averages the parents (a deterministic blend, but the parents themselves come
   from seeded selection); mutation adds seeded Gaussian-ish noise built from
   two uniforms, clamped to [0,1]. After enough generations the GA should land
   near x = 0.7 / fitness 1.0 within a generous tolerance. Reals are checked by
   tolerance only -- never stringified. *)

structure RealOptTests =
struct
  open Support
  structure G = Ga

  fun clamp x = if x < 0.0 then 0.0 else if x > 1.0 then 1.0 else x

  val target = 0.7
  fun fitness x = 1.0 - (x - target) * (x - target)

  fun random s = R.real01 s

  (* arithmetic-average (blend) crossover; deterministic given the parents. *)
  fun crossover a b s = ((a + b) / 2.0, s)

  (* mutate: add a small uniform perturbation in [-step, step], clamped. *)
  val step = 0.1
  fun mutate x s =
    let val (u, s') = R.real01 s
    in (clamp (x + (u * 2.0 - 1.0) * step), s') end

  val spec : real G.spec =
    { fitness = fitness, random = random, crossover = crossover, mutate = mutate }

  val params : G.params =
    { popSize = 80, generations = 120, eliteCount = 2, tournamentSize = 5 }

  fun run () =
    let
      val () = Harness.section "realopt: fitness peaks at the target"
      val () = checkApprox "f(0.7) = 1.0" (1.0, fitness target)
      val () = Harness.check "f(0.7) > f(0.0)" (fitness target > fitness 0.0)
      val () = Harness.check "f(0.7) > f(1.0)" (fitness target > fitness 1.0)

      val ({best = bestX, bestFitness, history}, _) = G.run spec params (R.seed 0wx7EA)

      val () = Harness.section "realopt: converges near the optimum"
      val () = Harness.check "history non-decreasing" (nonDecreasing history)
      val () = Harness.checkInt "history has generations+1 entries"
                 (#generations params + 1, List.length history)
      (* fitness within 1e-3 of the maximum after 120 generations. *)
      val () = checkApproxTol 1E~3 "best fitness near 1.0" (1.0, bestFitness)
      (* the genome itself within 0.05 of x = 0.7. *)
      val () = Harness.check "best genome near x = 0.7" (Real.abs (bestX - target) < 0.05)
      val () = checkApprox "bestFitness = fitness of returned genome"
                 (bestFitness, fitness bestX)
    in
      ()
    end
end
