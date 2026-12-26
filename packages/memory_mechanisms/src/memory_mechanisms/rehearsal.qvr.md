---
title: "Rehearsal buffers"
description: "A rehearsal buffer of fixed capacity as a signature of entry and displacement laws, with the uniform and rank-weighted displacement of Atkinson and Shiffrin (1968)."
---

In the model of [Atkinson and Shiffrin (1968)](https://doi.org/10.1016/S0079-7421%2808%2960422-3), a rehearsal buffer holds at most $r$ items. An arriving item enters the buffer, and once the buffer is full, an item that enters displaces a resident. Models of the buffer differ in two laws: the probability that an arriving item enters, and which resident it displaces. This module states the buffer by these two laws, so that a model of an experiment can take them from one place whatever the items and the schedule.

## Entry and displacement

`Buffer` is the signature of a buffer. Its family `Params` holds the parameters of a model, `capacity` gives $r$, `entry` gives the probability that an arriving item enters when a given number of places are occupied, and `displacement` gives, for an item that enters a full buffer, the law of the place it vacates. The places are counted from the oldest resident, and a law over $m$ places gives probability zero to the places at or past the occupancy. `displacement[m]` returns the vector of these probabilities. The two instances below each declare a distribution `Displaced[m]` over the indices of that vector. Its arguments are the fields of the buffer parameters and the occupancy. The caller takes $1 \leq \mathrm{occupied} \leq m$ and, for the ranked law, $0 < \delta < 1$.

The module gives the two displacement rules of Atkinson and Shiffrin's chapter. Below capacity, every arriving item enters, and at capacity an item enters with probability $\alpha$, which is 1 when every item is admitted. `Uniform` displaces each of the $r$ residents with probability $1/r$. `Ranked` displaces the resident of rank $k$ from the oldest with probability

$$\frac{\delta (1 - \delta)^{k - 1}}{1 - (1 - \delta)^r},$$

the rule of Experiment 4. The chapter's covert regime takes the limit of this rule as $\delta \to 0$, which is the uniform rule, and a property below checks that the two rules agree to within $10^{-5}$ at a small $\delta$.

`Residence(B)` gives the fate of a resident on one arrival under a buffer `B`. Its `evicted` is the probability that the arrival displaces the resident at a given place, which is the entry probability times the displacement law at that place when the buffer is full and zero otherwise, and `survives` is the complement of that probability. In Experiment 2 an arrival enters a full buffer with probability $\alpha$ and displaces a given resident with probability $\alpha / r$, which a test checks. This per-arrival eviction probability is called $h$ in the workspace's short-term example.

The contents of the buffer evolve as a Markov chain over sets of items, one step per arrival. Which items a buffer can hold depends on the experiment's stimuli, so an experiment states that chain as a relation over its own alphabet of items and takes the weights of its arcs from `entry` and `displacement`. A program can instead observe or sample the place directly from `Displaced`. The density and the sampler both read the vector given by `displacement`. Each conditions on entry, so varying the admission probability alone leaves the distribution over residents unchanged.

The following block defines `Buffer`, `Uniform`, `Ranked`, and `Residence`.

```qvr
import std.weights as Weights

instance random : Random

#! A rehearsal buffer: its capacity, the law of entry and the law of displacement.
export signature Buffer
    family Params : Type
    define capacity(p : Params) : Int !{}
    define entry(p : Params, occupied : Int) : Real !{}
    define displacement[m : Nat](p : Params, occupied : Int) : Real[Fin m] !{}

define probability[m : Nat](law : Real[Fin m], place : Int) : Real !{} =
    return sum(for q : Fin m. select(int(q) == place, law[q], 0.0))

define draw[m : Nat](law : Real[Fin m]) : Int !{random} =
    let rank <- perform random.sample[Int](site("place"), Categorical(probs=law))
    return rank

signature UniformLaw
    include Buffer
    distribution Displaced[m : Nat](capacity : Int, admission : Real, occupied : Int) [support=nonnegative_integer] : Int
        define sample() : Int !{random}

#! Each resident is displaced with probability 1/r.
export module Uniform : UniformLaw
    export family Params : Type = {capacity : Int, admission : Real}
    export define capacity(p : Params) : Int !{} =
        return p.capacity
    export define entry(p : Params, occupied : Int) : Real !{} =
        return select(occupied < p.capacity, 1.0, p.admission)
    export define displacement[m : Nat](p : Params, occupied : Int) : Real[Fin m] !{} =
        return for q : Fin m. select(int(q) < occupied, 1.0 / real(max(occupied, 1)), 0.0)
    #! The law of the place vacated when an item enters the full buffer.
    export distribution Displaced[m : Nat](capacity : Int, admission : Real, occupied : Int) [support=nonnegative_integer] : Int
        define log_density(y : Int) : Real !{} =
            let law <- displacement[m]({capacity = capacity, admission = admission}, occupied)
            let p <- probability[m](law, y)
            return log(p)
        define sample() : Int !{random} =
            let law <- displacement[m]({capacity = capacity, admission = admission}, occupied)
            draw[m](law)

signature RankedLaw
    include Buffer
    distribution Displaced[m : Nat](capacity : Int, admission : Real, delta : Real, occupied : Int) [support=nonnegative_integer] : Int
        define sample() : Int !{random}

#! The resident of rank k from the oldest is displaced with probability
#! delta (1 - delta)^(k - 1) / [1 - (1 - delta)^r].
export module Ranked : RankedLaw
    export family Params : Type = {capacity : Int, admission : Real, delta : Real}
    export define capacity(p : Params) : Int !{} =
        return p.capacity
    export define entry(p : Params, occupied : Int) : Real !{} =
        return select(occupied < p.capacity, 1.0, p.admission)
    export define displacement[m : Nat](p : Params, occupied : Int) : Real[Fin m] !{} =
        let total = 1.0 - exp(real(occupied) * log(1.0 - p.delta))
        return for q : Fin m. select(int(q) < occupied, p.delta * exp(real(int(q)) * log(1.0 - p.delta)) / total, 0.0)
    #! The law of the place vacated when an item enters the full buffer.
    export distribution Displaced[m : Nat](capacity : Int, admission : Real, delta : Real, occupied : Int) [support=nonnegative_integer] : Int
        define log_density(y : Int) : Real !{} =
            let law <- displacement[m]({capacity = capacity, admission = admission, delta = delta}, occupied)
            let p <- probability[m](law, y)
            return log(p)
        define sample() : Int !{random} =
            let law <- displacement[m]({capacity = capacity, admission = admission, delta = delta}, occupied)
            draw[m](law)

#! The fate of one resident on one arrival.
export module Residence(B : Buffer)
    export define evicted[m : Nat](p : B.Params, place : Int, occupied : Int) : Real !{} =
        let limit <- B.capacity(p)
        let enters <- B.entry(p, occupied)
        let law <- B.displacement[m](p, occupied)
        let chosen <- probability[m](law, place)
        return select(occupied >= limit, enters * chosen, 0.0)

    export define survives[m : Nat](p : B.Params, place : Int, occupied : Int) : Real !{} =
        let gone <- evicted[m](p, place, occupied)
        return 1.0 - gone
```

## Examples

The first test observes each possible rank under the ranked law. It also scores a place beyond the last resident under both laws. The [distribution checks](../../checks/test_declared_families.py) compare each sampler with its mass function.

The next test checks the rank-weighted rule of Experiment 4 at $r = 3$ and $\delta = 0.38$ against the printed law, evaluated separately: the three ranks are displaced with probabilities $0.38/(1 - 0.62^3)$, $0.38 \cdot 0.62/(1 - 0.62^3)$ and $0.38 \cdot 0.62^2/(1 - 0.62^3)$. Two further tests check the quantity $h = \alpha/r$ of Experiment 2 at the published $\alpha = 0.39$ and $r = 2$, that a buffer below capacity displaces nobody, and that each rule admits every arrival below capacity and an arrival with probability $\alpha$ at capacity. The two properties check, at occupancies from 1 to 5, that each displacement law sums to one over the occupied places and that the rank-weighted rule approaches the uniform one as $\delta$ goes to zero.

```qvr
object Trial : FinSet 1

program displaced(place : Int) : Trial -> Trial
    observe place <- Ranked.Displaced[3](capacity=3, admission=1.0, delta=0.38, occupied=3)
    return place

program uniform(place : Int) : Trial -> Trial
    observe place <- Uniform.Displaced[4](capacity=3, admission=0.39, occupied=3)
    return place

define weighed(place : Int, ranked : Bool) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        if ranked then
            displaced(place)
        else
            uniform(place)

define mass(place : Int, ranked : Bool) : Real !{} =
    let run <- weighed(place, ranked)
    return exp(weight_value(run[1]))

test "observing a displacement scores its rank in the buffer" [numbers=float64] =
    expect mass(0, true) == 0.38 / (1.0 - 0.62 * 0.62 * 0.62) within 1e-12
    expect mass(1, true) == 0.38 * 0.62 / (1.0 - 0.62 * 0.62 * 0.62) within 1e-12
    expect mass(2, true) == 0.38 * 0.62 * 0.62 / (1.0 - 0.62 * 0.62 * 0.62) within 1e-12
    expect mass(3, true) == 0.0 within 0
    expect mass(0, false) == 1.0 / 3.0 within 1e-12
    expect mass(2, false) == 1.0 / 3.0 within 1e-12
    expect mass(3, false) == 0.0 within 0

module UniformResidence = Residence(Uniform)

define ranked_place(place : Int) : Real !{} =
    let p : Ranked.Params = {capacity = 3, admission = 1.0, delta = 0.38}
    let law <- Ranked.displacement[3](p, 3)
    return law[place]

define experiment_two(occupied : Int) : Real !{} =
    let p : Uniform.Params = {capacity = 2, admission = 0.39}
    UniformResidence.evicted[2](p, 0, occupied)

test "the rank-weighted rule of Experiment 4" [numbers=float64] =
    expect ranked_place(0) == 0.4989024146876871 within 1e-14
    expect ranked_place(1) == 0.30931949710636597 within 1e-14
    expect ranked_place(2) == 0.1917780882059469 within 1e-14

test "a full buffer displaces a given resident with probability alpha over r" [numbers=float64] =
    expect experiment_two(2) == 0.195 within 1e-15
    expect experiment_two(1) == 0.0 within 0

define admits(occupied : Int, ranked : Bool) : Real !{} =
    let flat : Uniform.Params = {capacity = 2, admission = 0.39}
    let weighted : Ranked.Params = {capacity = 2, admission = 0.39, delta = 0.38}
    if ranked then
        Ranked.entry(weighted, occupied)
    else
        Uniform.entry(flat, occupied)

test "each rule admits every arrival below capacity and alpha of them at capacity" =
    expect admits(0, false) == 1.0 exactly
    expect admits(1, false) == 1.0 exactly
    expect admits(2, false) == 0.39 exactly
    expect admits(1, true) == 1.0 exactly
    expect admits(2, true) == 0.39 exactly

define uniform_total(occupied : Int) : Real !{} =
    let p : Uniform.Params = {capacity = 5, admission = 1.0}
    let law <- Uniform.displacement[5](p, occupied)
    return sum(law)

define ranked_total(occupied : Int, delta : Real) : Real !{} =
    let p : Ranked.Params = {capacity = 5, admission = 1.0, delta = delta}
    let law <- Ranked.displacement[5](p, occupied)
    return sum(law)

define limit_gap(occupied : Int) : Real !{} =
    let ranked : Ranked.Params = {capacity = 5, admission = 1.0, delta = 0.000001}
    let uniform : Uniform.Params = {capacity = 5, admission = 1.0}
    let near <- Ranked.displacement[5](ranked, occupied)
    let flat <- Uniform.displacement[5](uniform, occupied)
    return max(abs(near - flat))

property "each displacement law sums to one over the occupied places" [numbers=float64] forall (occupied : Int in [1, 2, 3, 4, 5], delta : Real in [1/10, 38/100, 9/10]) =
    expect uniform_total(occupied) == 1.0 within 1e-12
    expect ranked_total(occupied, delta) == 1.0 within 1e-12

property "the rank-weighted rule approaches the uniform rule as delta goes to zero" [numbers=float64] forall (occupied : Int in [1, 2, 3, 4, 5]) =
    expect limit_gap(occupied) == 0.0 within 1e-5
```

## References

- Atkinson, R. C., & Shiffrin, R. M. (1968). Human memory: A proposed system and its control processes. In K. W. Spence & J. T. Spence (Eds.), *The Psychology of Learning and Motivation* (Vol. 2, pp. 89–195). Academic Press. [doi:10.1016/S0079-7421(08)60422-3](https://doi.org/10.1016/S0079-7421%2808%2960422-3)
