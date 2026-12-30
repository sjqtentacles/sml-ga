(* ga.sig

   A generic, fully deterministic genetic-algorithm optimizer in pure Standard
   ML, layered on top of the vendored `sml-prng` library for *all* randomness.

   The optimizer is parametric in the genome type `'g`: the caller supplies a
   problem `spec` of pure operators (a fitness function plus the stochastic
   `random`/`crossover`/`mutate` builders) and the driver threads a seeded
   `sml-prng` state through every random decision — initial population,
   parent selection, crossover points, and mutation. There is no ambient
   randomness, no clock, no FFI, no IO, and no threads, so the *same seed*
   always reproduces the *exact same* run, byte-identically under MLton and
   Poly/ML.

   Determinism contract. Every stochastic operator takes the current PRNG
   `state` as its last argument and returns the produced value paired with the
   successor `state`; the driver never calls a generator without threading the
   returned state forward. Fitness is assumed pure and side-effect free.

   Selection. Parents are chosen by *tournament selection*: for each parent the
   driver samples `tournamentSize` competitors uniformly (with replacement)
   from the current population and keeps the one of highest fitness (ties
   resolved toward the earlier competitor). Larger tournaments raise selection
   pressure toward fitter individuals.

   Elitism + generational replacement. Each generation, the `eliteCount`
   fittest individuals are copied unchanged into the next generation (so the
   best fitness is monotonically non-decreasing across generations), and the
   remaining slots are filled by selecting two parents, crossing them over, and
   mutating the child. Fitness is *maximized*. *)

signature GA =
sig
  (* The PRNG state threaded through every stochastic operation. *)
  type state

  (* A problem specification, generic over the genome type `'g`. All stochastic
     operators take the current PRNG `state` last and return `(value, state')`.

       fitness   : score a genome (higher is better); pure, deterministic.
                   NaN ranks below every number.
       random    : build one fresh random genome.
       crossover : recombine two parents into one child.
       mutate    : perturb a genome. *)
  type 'g spec =
    { fitness   : 'g -> real
    , random    : state -> 'g * state
    , crossover : 'g -> 'g -> state -> 'g * state
    , mutate    : 'g -> state -> 'g * state }

  (* Run-time knobs.
       popSize        : number of genomes per generation (>= 1).
       generations    : number of generations to evolve (>= 0).
       eliteCount     : fittest genomes copied unchanged each generation
                        (0 <= eliteCount <= popSize).
       tournamentSize : competitors per tournament selection (>= 1). *)
  type params =
    { popSize        : int
    , generations    : int
    , eliteCount     : int
    , tournamentSize : int }

  (* Raised by `evolve` and `run` when a knob they use is outside the range
     above, and by `evolve` on an empty population. *)
  exception Params of string

  (* A population: the current generation's genomes (length = popSize). *)
  type 'g population = 'g list

  (* `initPopulation spec n s` builds a population of `n` fresh random genomes,
     threading the PRNG state. *)
  val initPopulation : 'g spec -> int -> state -> 'g population * state

  (* `evolve spec params pop s` advances `pop` by a single generation:
     elites are preserved and the rest are produced by tournament selection,
     crossover, and mutation. Returns the next population and PRNG state.
     `generations` is ignored. *)
  val evolve : 'g spec -> params -> 'g population -> state -> 'g population * state

  (* `best spec pop` is the fittest genome in `pop` paired with its fitness.
     Raises `Empty` on an empty population. *)
  val best : 'g spec -> 'g population -> 'g * real

  (* `run spec params s` seeds a random population and evolves it for
     `generations` generations, returning the best genome found (in any
     generation, not just the last; the earliest one on ties), its fitness,
     and the best-fitness `history`: the best fitness of the initial random
     population followed by the best fitness after each evolution step, so the
     list has `generations + 1` entries in chronological order, along with the
     final PRNG state.

     With `eliteCount >= 1` the history is monotonically non-decreasing. *)
  val run : 'g spec -> params -> state
            -> { best : 'g, bestFitness : real, history : real list } * state
end
