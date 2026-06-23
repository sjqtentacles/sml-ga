(* support.sml -- shared helpers for the sml-ga tests.

   Fitness values and genome coordinates are floating point, so comparisons go
   through an explicit epsilon (`approx`) rather than string or structural
   equality: `Real.toString` differs between MLton and Poly/ML, and the
   closed-form expectations only match up to rounding. A loose `eps` (1e-9)
   pins the algebraic identities; looser tolerances are passed explicitly where
   a stochastic search only gets *near* an optimum.

   The GA is instantiated on the SplitMix64 generator from the vendored
   sml-prng; `seed` builds a starting state from a single 64-bit word and every
   stochastic step threads the returned state forward, so a fixed seed pins an
   entire run. *)

structure Support =
struct
  val eps = 1E~9

  fun approx (a, b) = Real.abs (a - b) <= eps

  (* approx with a caller-supplied tolerance. *)
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))

  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  (* The PRNG the suite drives the GA with. *)
  structure R = Prng.SplitMix64

  (* A list is non-decreasing iff each element is >= its predecessor. Used to
     assert that elitism makes the best-fitness history monotone. *)
  fun nonDecreasing [] = true
    | nonDecreasing [_] = true
    | nonDecreasing (a :: b :: rest) =
        a <= b + eps andalso nonDecreasing (b :: rest)
end
