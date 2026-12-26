---
title: "Recognition and motor adaptation"
description: "Two repeated recognition tests that share one incomplete trace, and error-clamp trials that stop once spontaneous recovery appears."
---

The probability of a whole record is not a product of response probabilities when the responses share a memory state or when the experiment stops on a response. This module places models from `memory_mechanisms` in two experiments and computes the probabilities of their records with `interaction`. In the first, two responses depend on the same incomplete memory. In the second, the experiment ends when the participant's behavior meets a condition.

Both experiments use values chosen so that every probability is an exact rational number. They illustrate how the components compose, and they are not fits to data.

## Two tests of one event

An event with features $(1, 1)$ is studied once, and each feature is stored with probability $1/2$, independently. The same event is then tested twice, and the response is "old" if the intensity of its [echo](../../../../packages/memory_mechanisms/src/memory_mechanisms/traces.qvr.md#the-echo-in-minerva-2), in the sense of MINERVA 2 ([Hintzman, 1984](https://doi.org/10.3758/BF03202365)), is at least $1/2$.

If both features are stored, the intensity is 1. If one is stored, the similarity of the probe to the trace is $1/2$ and the intensity is $(1/2)^3 = 1/8$, and if neither is stored, the intensity is 0. The response is thus "old" on both tests with probability $1/4$, which is the probability that both features are stored, and the two responses never differ. Treating the tests as independent would instead give $1/16$.

The model's state is the matrix of its traces, with one row for the one studied event. Before the study trial the row is zero, and a row of zeros adds nothing to an echo, so the state needs no separate mark for an event not yet stored. The response is a [rating](../../../../packages/memory_mechanisms/src/memory_mechanisms/choice.qvr.md) against the single criterion $1/2$.

## Ending an experiment on a response

In the second experiment, the two processes of the [motor model](../../../../packages/memory_mechanisms/src/memory_mechanisms/motor.qvr.md) start in states $-1$ and $1$, with retention $1/2$ and $3/4$. The experiment consists of error-clamp trials, on which the error is zero whatever the response, and it ends once the compensation reaches $1/4$. The learning rates in the code, $1/2$ and $1/8$, multiply that zero error and so do not affect the record.

The compensation is $0$ on the first trial and $-1/2 + 3/4 = 1/4$ on the second, where the experiment ends. This is the pattern that [Smith et al. (2006)](https://doi.org/10.1371/journal.pbio.0040179) term spontaneous recovery, in which compensation returns without any error because the fast process decays first. The example stipulates the two starting states, which have the signs that adaptation followed by a brief reversal would leave; it does not derive them from a training schedule.

With a horizon of two clamp trials, the record that the experiment stopped on the second trial has probability one. With a horizon of one trial, the record that the experiment is still running has probability one.

Each experiment is a program whose weight is the probability of its record. In the first, the study trial's mask is summed out by `marginalize`, and both ratings are observed against the one stored trace. In the second, a scan carries the two motor processes through the clamp trials, and the program observes the trial on which the experiment stopped.

```qvr
import std.data as D
import std.weights as Weights
import memory_mechanisms.choice as C
import memory_mechanisms.motor as Motor
import memory_mechanisms.recognition as Rec
import interaction as I

object Trial : FinSet 1
object Mask : FinSet 4
object Probe : FinSet 2
object Stop : FinSet 3

# The rating of a probe of the trace stored under a mask of the one event.
define reported(keep : Bool[Fin 1, Fin 2]) : Int !{} =
    let evidence <- Rec.intensity[1, 2]([[1.0, 1.0]], keep, [1.0, 1.0])
    C.rating[1](evidence, [0.5])

# The study trial draws the mask from its law, with each feature stored
# with probability 1/2, and is summed out; both probes read the trace that
# it stored, and the record gives the two ratings.
program recognition(law : Real[Fin 4], keeps : Bool[Fin 4, Fin 1, Fin 2], responses : Int[Fin 2]) : Trial -> Trial
    marginalize mask : Mask <- Categorical(probs=law)
        let keep = keeps[mask]
        let report <- reported(keep)
        observe responses : Probe <- C.Point(value=report)
    let first = responses[0]
    return first

define weigh_recognition(responses : Int[Fin 2]) : Int * LogWeight !{} =
    let law <- Rec.mask_law[4, 1, 2](0.5)
    let keeps <- Rec.masks[4, 1, 2]()
    handle score with Weights.weigh[Int] in
        recognition(law, keeps, responses)

# The model of the first experiment as a source of records: a record is the
# pair of ratings, and its probability is the program's weight.
module Recognition : I.Recorded
    export family Record : Type = Int[Fin 2]
    export define probability(record : Int[Fin 2]) : Real !{} =
        let run <- weigh_recognition(record)
        return exp(weight_value(run[1]))

module RecognitionMass = I.Mass(Recognition)

define every_rating_pair() : Real !{} =
    let none : D.List[Int[Fin 2]] = D.Nil
    RecognitionMass.total(D.Cons([0, 0], D.Cons([0, 1], D.Cons([1, 0], D.Cons([1, 1], none)))))

test "joint recognition with a persistent encoding mask" [numbers=float64] =
    expect Recognition.probability([1, 1]) == 0.25 within 1e-15
    expect Recognition.probability([1, 0]) == 0.0 within 0
    expect Recognition.probability([0, 1]) == 0.0 within 0
    expect Recognition.probability([0, 0]) == 0.75 within 1e-15
    expect every_rating_pair() == 1.0 within 1e-15

# A clamp trial carries the two processes, whether the experiment is still
# running, and the last compensation; the error is zero whatever the
# response, and a trial after the stop leaves the state as it was.
record Clamped {states : Real[Fin 2], active : Bool, output : Real}

define clamp_trial(current : Clamped, trial : Int) : Clamped !{} =
    let output <- Motor.Parallel.expression[2](current.states, [0.5, 0.75], [0.5, 0.125])
    let next <- Motor.Parallel.update[2](current.states, [0.5, 0.75], [0.5, 0.125], 0.0)
    let still = current.active && output < 0.25
    return {states = select(current.active, next, current.states), active = still, output = select(current.active, output, current.output)}

define clamped[k : Nat]() : Clamped[Fin k] !{} =
    let start : Clamped = {states = [-1.0, 1.0], active = true, output = 0.0}
    scan(for t : Fin k. int(t), start, current -> t -> clamp_trial(current, t))

define compensations() : Real[Fin 2] !{} =
    let path <- clamped[2]()
    return [path[0].output, path[1].output]

# The record of a horizon of k clamp trials is the trial on which the
# experiment stopped, or 2 if it is still running after the k-th trial.
define stop_trial[k : Nat]() : Int !{} =
    let path <- clamped[k]()
    return min(for t : Fin k. select(not path[t].active, int(t), 2))

program stopping(stopped : Int, first : Int) : Trial -> Trial
    observe stopped <- C.Point(value=first)
    return stopped

define weigh_stop(stopped : Int, first : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        stopping(stopped, first)

# The clamp experiment with a horizon of two trials and of one, each as a
# source of records: a record is the trial on which the experiment stopped.
module TwoClamps : I.Recorded
    export family Record : Type = Int
    export define probability(stopped : Int) : Real !{} =
        let first <- stop_trial[2]()
        let run <- weigh_stop(stopped, first)
        return exp(weight_value(run[1]))

module OneClamp : I.Recorded
    export family Record : Type = Int
    export define probability(stopped : Int) : Real !{} =
        let first <- stop_trial[1]()
        let run <- weigh_stop(stopped, first)
        return exp(weight_value(run[1]))

test "a response-contingent clamp ends after the rebound is recorded" [numbers=float64] =
    expect compensations() == [0.0, 0.25] within 1e-15
    expect TwoClamps.probability(1) == 1.0 within 0
    expect TwoClamps.probability(0) == 0.0 within 0

test "a horizon of one trial leaves the experiment running" [numbers=float64] =
    expect OneClamp.probability(2) == 1.0 within 0
    expect OneClamp.probability(0) == 0.0 within 0
```

## References

- Hintzman, D. L. (1984). MINERVA 2: A simulation model of human memory. *Behavior Research Methods, Instruments, & Computers*, 16(2), 96–101. [doi:10.3758/BF03202365](https://doi.org/10.3758/BF03202365)
- Smith, M. A., Ghazizadeh, A., & Shadmehr, R. (2006). Interacting adaptive processes with different timescales underlie short-term motor learning. *PLoS Biology*, 4(6), e179. [doi:10.1371/journal.pbio.0040179](https://doi.org/10.1371/journal.pbio.0040179)
