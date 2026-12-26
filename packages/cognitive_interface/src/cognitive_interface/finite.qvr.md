---
title: "Timed models in interaction with a task"
description: "The probability of a record of a timed model, whose inputs are events admitted by a clock, as the weight of the model's program."
---

In some tasks the next input depends on when the participant responded, as well as on what the response was. A picture may appear some time after the eyes reach a certain place, for instance. This module adds time to the [interaction](../../../interaction/src/interaction.qvr.md) of a model with a task. Inputs are [events](../cognitive_interface.qvr.md#events-and-availability), and a timed model gives the probability of a record of its responses to a list of input events.

## Models and tasks

A timed model is a [model with continuous or timed states](../../../interaction/src/interaction.qvr.md#models) in the sense of `interaction`: a program whose discrete responses are observed where a record gives them and marginalized where it does not, and whose state, including the time of the last input, is carried from one input to the next. Since the time of each input is given, the model can take into account how much time has passed. The probability of a record is the program's weight.

`TimedModel` is the signature of such a model. It includes the [clock](../cognitive_interface.qvr.md#events-and-availability) of its times, its families are the inputs and the records, and its `probability` gives the probability of a record given the list of input events. A task whose next input depends on the responses is part of the model's program, which computes the time of the next input from the response that it observes or marginalizes.

## Runs in time

A run admits an input only if the clock places the time of the last input at or before the input's availability, and the input's occurrence at or before its availability. An input may thus not become available before the previous one or before it occurs. `Admitted(K)` checks a list of inputs against these two conditions under the clock `K`, comparing the first input with the `origin` that the caller passes, and reports a violation as `InvalidClock`. With a reflexive clock, inputs at the same time are admitted and are processed in the order given.

`Timed(M)` gives the probability of a record of a timed model `M` once its inputs are admitted, and `InvalidClock` otherwise, so the model's program is never run on inputs that its clock rejects. The next block defines the problem, the check, the signature, and the module.

```qvr
import std.data as D
import clocks.timelines as TL
import cognitive_interface as C

#! An input that became available before it occurred, or before the last one.
export family ClockProblem : Type deriving (Eq)
    constructor InvalidClock : ClockProblem

# The time of the last admitted input, or the problem of a rejected one.
family Admission[T : Type] : Type = D.Result[ClockProblem, T]

#! The check of timed inputs against a clock.
export module Admitted(K : TL.Timeline)
    #! The inputs, if each is available at or after its occurrence and the last input.
    export define admitted[I : Type](origin : K.Time, inputs : D.List[C.Event[K.Time, I]]) : D.Result[ClockProblem, D.List[C.Event[K.Time, I]]] !{} =
        let last <- D.fold_left[C.Event[K.Time, I], Admission[K.Time]](admit, D.Ok(origin), inputs)
        case last
            D.Err(problem) =>
                return D.Err(problem)
            D.Ok(_) =>
                return D.Ok(inputs)
    where
        define admit(previous : Admission[K.Time], input : C.Event[K.Time, I]) : Admission[K.Time] !{} =
            case previous
                D.Err(problem) =>
                    return D.Err(problem)
                D.Ok(at) =>
                    let forward <- K.before(at, input.available)
                    let available <- K.before(input.occurred, input.available)
                    if forward && available then
                        return D.Ok(input.available)
                    else
                        return D.Err(InvalidClock)

#! A model whose inputs are timed events, with the probability of a record.
export signature TimedModel
    include TL.Timeline
    family Input : Type
    family Record : Type
    define probability(inputs : D.List[C.Event[Time, Input]], record : Record) : Real !{}

#! The probability of a record once the model's clock admits the inputs.
export module Timed(M : TimedModel)
    module Checked = Admitted(M)

    export define probability(
        origin : M.Time, inputs : D.List[C.Event[M.Time, M.Input]], record : M.Record,
    ) : D.Result[ClockProblem, Real] !{} =
        let admission <- Checked.admitted[M.Input](origin, inputs)
        case admission
            D.Err(problem) =>
                return D.Err(problem)
            D.Ok(checked) =>
                let p <- M.probability(checked, record)
                return D.Ok(p)
```

The module has no tests of its own. The [example of active perception](examples/active_perception.qvr.md) checks the viewer's records, the records that end before the second input, and an input rejected under each of the two clock conditions.
