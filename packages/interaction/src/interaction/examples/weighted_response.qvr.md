---
title: Reading a weighted response
description: A step has two possible actions. The probability of the selected action is the weight of a program that observes it.
---

This example computes the probability that a step assigns to one action. A step has two possible actions, recalling an item with weight $3/4$ and omitting it with weight $1/4$. The program draws the action from these weights, and its weight when it observes the recall action is the probability of that action, $3/4$, which the test checks.

```qvr
import std.weights as Weights

object Trial : FinSet 1
object ResponsePosition : Int

# Action 0 is recall and action 1 is omit.
program respond(action : Fin 2) : Trial -> ResponsePosition
    observe action <- Categorical(probs=[0.75, 0.25])
    let position = int(action)
    return position

define weighed(action : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        respond(from_int[Fin 2](action))

define probability() : Real !{} =
    let run <- weighed(0)
    return exp(weight_value(run[1]))

test "the selected action has three quarters of the mass" [numbers=float64] =
    expect probability() == 0.75 within 1e-15
```
