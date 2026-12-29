# sml-ga

A generic, fully deterministic **genetic-algorithm optimizer** in pure Standard
ML. The driver is parametric in the genome type: you supply a problem *spec*
(fitness plus the stochastic `random`/`crossover`/`mutate` builders) and `sml-ga`
evolves a population toward higher fitness using tournament selection, elitism,
and generational replacement. It is built on top of
[`sml-prng`](https://github.com/sjqtentacles/sml-prng) for **all** randomness —
the initial population, parent selection, crossover points, and mutation are
*every one* drawn from a single seeded PRNG state threaded through the run. No
FFI, no external runtime dependencies, and **deterministic**, byte-identically
under both [MLton](http://mlton.org/) and [Poly/ML](https://www.polyml.org/).

[![CI](https://github.com/sjqtentacles/sml-ga/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-ga/actions/workflows/ci.yml)

## Status

- 54 assertions, green on MLton and Poly/ML.
- Basis-library + vendored `sml-prng` only; deterministic across compilers.
- Vendors `sml-prng` (Layout B) under
  `lib/github.com/sjqtentacles/sml-prng/`, so the repo builds standalone.

## Purity

No FFI, no IO inside the library, no wall-clock, **no ambient randomness**, and
no threads. *Every* stochastic decision — building the initial population,
selecting parents, choosing crossover cuts, applying mutation — consumes the
seeded `sml-prng` state and returns its successor, so the same seed always
reproduces the **exact same** run across runs, machines, and compilers. The
test suite and the demo are byte-identical under MLton and Poly/ML. Fitness and
genome coordinates are `real`, so tests compare them through an explicit
tolerance (`Support.approx`), never string or structural equality on reals.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-ga
smlpkg sync
```

Include the MLB from your own (it pulls in the vendored `sml-prng`):

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-ga/... (via smlpkg)
in
  ...
end
```

This brings `structure Ga` (and the vendored `Prng`) into scope.

## Quick start

OneMax — maximize the number of 1-bits in a fixed-length bitstring (the optimum
is the all-ones string). A genome is a `bool list`; all randomness threads the
PRNG state from `Prng.SplitMix64`.

```sml
structure R = Prng.SplitMix64

val len = 24
fun fitness bits =
  Real.fromInt (List.foldl (fn (b, n) => if b then n + 1 else n) 0 bits)

fun random s =
  let fun loop (0, acc, s) = (acc, s)
        | loop (k, acc, s) = let val (b, s') = R.bool s in loop (k - 1, b :: acc, s') end
  in loop (len, [], s) end

fun crossover a b s =                 (* single-point cut, seeded *)
  let val (cut, s') = R.intRange (1, len - 1) s
      fun take (_, [], acc) = List.rev acc
        | take (0, _, acc) = List.rev acc
        | take (n, x :: xs, acc) = take (n - 1, xs, x :: acc)
      fun drop (0, xs) = xs | drop (_, []) = [] | drop (n, _ :: xs) = drop (n - 1, xs)
  in (take (cut, a, []) @ drop (cut, b), s') end

fun mutate bits s =                   (* flip each bit with prob 1/len *)
  let val p = 1.0 / Real.fromInt len
      fun loop ([], acc, s) = (List.rev acc, s)
        | loop (b :: bs, acc, s) =
            let val (u, s') = R.real01 s
            in loop (bs, (if u < p then not b else b) :: acc, s') end
  in loop (bits, [], s) end

val spec : bool list Ga.spec =
  { fitness = fitness, random = random, crossover = crossover, mutate = mutate }

val params : Ga.params =
  { popSize = 60, generations = 80, eliteCount = 2, tournamentSize = 4 }

(* a fixed seed pins the entire run *)
val ({ best, bestFitness, history }, _) = Ga.run spec params (R.seed 0wx0A11A5)
(* bestFitness -> 24.0 (all ones); history is non-decreasing *)
```

## API (`signature GA`)

```sml
type state                              (* = Prng.SplitMix64.state *)

type 'g spec =
  { fitness   : 'g -> real
  , random    : state -> 'g * state
  , crossover : 'g -> 'g -> state -> 'g * state
  , mutate    : 'g -> state -> 'g * state }

type params =
  { popSize : int, generations : int, eliteCount : int, tournamentSize : int }

exception Params of string              (* knob out of range *)

type 'g population = 'g list

val initPopulation : 'g spec -> int -> state -> 'g population * state
val evolve         : 'g spec -> params -> 'g population -> state -> 'g population * state
val best           : 'g spec -> 'g population -> 'g * real
val run            : 'g spec -> params -> state
                     -> { best : 'g, bestFitness : real, history : real list } * state
```

Fitness is **maximized**. `run spec params s` seeds a random population, evolves
it for `generations` generations, and returns the fittest genome found, its
fitness, and the best-fitness `history` (the initial population's best fitness
followed by the best after each generation, so `generations + 1` entries in
chronological order), plus the final PRNG state. With `eliteCount >= 1` the
history is monotonically non-decreasing. The genome returned is the best of
*all* generations, so without elitism it can beat the last history entry.

`run` and `evolve` raise `Params` unless `popSize >= 1`,
`0 <= eliteCount <= popSize` and `tournamentSize >= 1` (and, for `run`,
`generations >= 0`). A NaN fitness ranks below every number.

### Conventions

- **Selection — tournament.** For each parent, `tournamentSize` competitors are
  sampled uniformly *with replacement* from the current population and the
  fittest is kept (ties resolved toward the earlier competitor). Larger
  tournaments raise selection pressure toward fitter individuals.
- **Elitism + generational replacement.** Each generation the `eliteCount`
  fittest genomes are copied unchanged into the next generation; the remaining
  slots are filled by selecting two parents, crossing them over, and mutating
  the child. Because the best individual always survives, the best fitness is
  monotonically non-decreasing.
- **Ranking.** Elite selection uses a self-contained **stable merge sort**
  (Basis-only, *not* `ListMergeSort`) ordering by fitness descending with ties
  broken by original position, so elite choice is total and deterministic.
- **All randomness is threaded.** Every stochastic operator takes the PRNG
  `state` last and returns `(value, state')`; the driver never draws without
  threading the successor state forward.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml
make clean
```

Both compilers run the same strict-TDD suite (54 assertions):

- **OneMax** — the GA improves monotonically (elitism) and reaches within two
  bits of the all-ones optimum after enough generations; `bestFitness` equals
  the fitness of the returned genome and the final history entry;
- **determinism** — two runs from the same seed produce the *exact same* best
  genome, fitness, and history (compared by tolerance, never stringified), and
  even leave the PRNG in the same final state; a different seed changes the run;
- **elitism** — a single `evolve` never lowers the population's best fitness,
  `eliteCount = popSize` preserves the best exactly, and a full run's history is
  non-decreasing;
- **tournament selection** — with neutral (identity) crossover/mutation,
  repeated evolution drives the share of fit individuals upward, larger
  tournaments select at least as hard as smaller ones, and a size-1 tournament
  applies no pressure (statistical, with generous slack; reproducible via a
  fixed seed);
- **continuous optimization** — maximizing `f(x) = 1 - (x - 0.7)^2` on `[0,1]`
  real genomes converges to within `1e-3` of fitness `1.0` and within `0.05` of
  `x = 0.7`.

## Vendoring

This library depends on
[`sml-prng`](https://github.com/sjqtentacles/sml-prng), whose sources are
vendored verbatim under `lib/github.com/sjqtentacles/sml-prng/` (`prng.sig`,
`prng.sml`, and `prng.mlb`). `src/ga.mlb` references that `prng.mlb` first, then
`ga.sig`/`ga.sml`; the Poly/ML `use`-chain loads the vendored signature and
structure first, in dependency order. `sml.pkg` records the dependency in its
`require` block so `smlpkg sync` can refresh it. The GA is instantiated on the
`Prng.SplitMix64` generator, so `Ga.state = Prng.SplitMix64.state`.

## Example

`make example` solves a 32-bit OneMax instance (output is byte-identical under
MLton and Poly/ML):

```
=== sml-ga demo (OneMax) ======================================

Maximize the number of 1-bits in a 32-bit string.
  popSize = 50, generations = 60, eliteCount = 2, tournamentSize = 4
  optimum fitness = 32.0 (the all-ones string)

Seed 0x5EED. Best-fitness history (initial + each generation):
  23.0 24.0 25.0 28.0 28.0 28.0 31.0 31.0 31.0 32.0
  32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0
  32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0
  32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0
  32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0
  32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0 32.0
  32.0

Best genome found:
  11111111111111111111111111111111
  fitness = 32.0 / 32.0

Same seed reproduces the same run: yes

===============================================================
```

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on some code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
