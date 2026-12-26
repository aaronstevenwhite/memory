---
title: "Refusal fixtures"
description: "Programs and runs that the refusal checks of the interaction package require to stop with an error."
---

`checks/test_refusals.py` loads this module and requires each run below to stop with an error: a gate whose weights total zero, a gate with an infinite weight, and the attempts task at a rate above one.

```qvr
import std.weights as Weights
import interaction as K
import interaction.runs as Runs

object Trial : FinSet 1
object ResponsePosition : Int
object Gate : FinSet 2

# A gate whose weights have a total of zero.
program zero_total(outcome : Fin 2) : Trial -> ResponsePosition
    let gate = [0.0, 0.0]
    marginalize stopped : Gate <- Categorical(probs=gate)
        let law = [0.5, 0.5]
        observe outcome <- Categorical(probs=law)
    let position = int(outcome)
    return position

# A gate with an infinite weight: exp(1000) overflows in double precision.
program infinite_weight(outcome : Fin 2) : Trial -> ResponsePosition
    let gate = [exp(1000.0), 1.0]
    marginalize stopped : Gate <- Categorical(probs=gate)
        let law = [0.5, 0.5]
        observe outcome <- Categorical(probs=law)
    let position = int(outcome)
    return position

define weigh_zero(outcome : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        zero_total(from_int[Fin 2](outcome))

define zero_total_probability(outcome : Int) : Real !{} =
    let run <- weigh_zero(outcome)
    return exp(weight_value(run[1]))

define weigh_infinite(outcome : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        infinite_weight(from_int[Fin 2](outcome))

define infinite_weight_probability(outcome : Int) : Real !{} =
    let run <- weigh_infinite(outcome)
    return exp(weight_value(run[1]))

# Attempts at a rate above one, so that the failure arc has weight -1/2.
module Overrate : Runs.AttemptRate
    export define success() : Real !{} =
        return 1.5

module OverrateRuns = K.Run(Runs.Attempts(Overrate))

define overrated(record : String) : Real !{} =
    OverrateRuns.probability(record)
```
