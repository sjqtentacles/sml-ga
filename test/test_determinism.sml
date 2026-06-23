(* test_determinism.sml -- the same seed reproduces the EXACT same run.

   All randomness flows from the seeded sml-prng threaded through the state, so
   two `run`s with the same seed must produce identical results: the same best
   genome, the same best fitness, and the same best-fitness history element for
   element. Reals are compared with a tight tolerance (never stringified), but
   because both runs execute the identical sequence of pure operations the
   values are in fact bit-for-bit equal. A run from a different seed is
   expected to differ somewhere (a sanity check that the seed actually drives
   the search). *)

structure DeterminismTests =
struct
  open Support
  structure G = Ga

  (* Reuse the OneMax problem and parameters. *)
  val spec = OneMaxTests.spec
  val params = OneMaxTests.params

  fun listEqApprox (xs, ys) =
    List.length xs = List.length ys
    andalso ListPair.all (fn (a, b) => approx (a, b)) (xs, ys)

  fun run () =
    let
      val seed = 0wxBEEF

      val ({best = b1, bestFitness = f1, history = h1}, st1) = G.run spec params (R.seed seed)
      val ({best = b2, bestFitness = f2, history = h2}, st2) = G.run spec params (R.seed seed)

      val () = Harness.section "determinism: same seed -> identical run"
      val () = checkApprox "bestFitness identical" (f1, f2)
      val () = Harness.checkBool "best genome identical" (true, b1 = b2)
      val () = Harness.check "history identical (elementwise)" (listEqApprox (h1, h2))
      val () = Harness.checkInt "history lengths identical" (List.length h1, List.length h2)

      (* The whole run is reproducible: even the final PRNG state coincides, so
         a downstream draw would also match. *)
      val (w1, _) = R.next st1
      val (w2, _) = R.next st2
      val () = Harness.checkBool "final PRNG state coincides" (true, w1 = w2)

      val () = Harness.section "determinism: different seed -> different run"
      val ({best = b3, bestFitness = f3, history = h3}, _) =
        G.run spec params (R.seed 0wx1234)
      (* Some observable must differ (overwhelmingly likely): best genome,
         fitness, or the history. *)
      val differs = not (b1 = b3) orelse not (approx (f1, f3))
                    orelse not (listEqApprox (h1, h3))
      val () = Harness.check "a different seed changes the run" differs
    in
      ()
    end
end
