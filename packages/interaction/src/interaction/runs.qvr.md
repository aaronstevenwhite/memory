---
title: "Models in interaction with a task"
description: "A model run through an adaptive task as the join of two Markov relations, with the exact probability of a record, a truncated record, and a record the task cannot produce."
---

In an adaptive task, each input is chosen from the participant's earlier responses. This module runs a model through such a task, as an instance of the [session](../interaction.qvr.md#models) of `interaction`, and computes the probability of its records.

## Tasks and the probability of a record

A task reads the responses and offers the next input, so it is a relation from responses to inputs, and the model is a relation from inputs to responses. Their join, `Run(P)`, gives each record of responses the probability

$$\prod_n K(s_{n+1}, a_n \mid s_n, i_n),$$

summed over the paths of states that spell it, where $i_n$ is what the task offers at step $n$. A record of $h$ responses is a record of a run with a *horizon* of $h$ inputs. When the task is deterministic given the responses, as here, the state of the task at the end of a record is a function of the record, and so whether the task ended or would have offered a further input is a property of the record itself. A record after which the task would still offer an input is *truncated*, and its probability is the probability that the run reaches the horizon with the task still open. The records of a horizon partition the runs, so their probabilities sum to one.

A record that the model and the task cannot produce together has probability exactly zero, since no path of the joined relation spells it. A response that the task did not ask for is one such record, and so is a response that the model never gives to the input the task offers.

## The attempts task

A person attempts an item until they succeed. An attempt succeeds with a probability $p$, which `Attempts(Q)` reads from a module `Q : AttemptRate`, and `Quarter` sets $p = 1/4$. The task offers an attempt at the start and after each failure, and once the person has succeeded it offers an idle input, to which the model responds with `nothing`. The model has one state and answers each input independently of the earlier ones, and the task has two states, `open` and `closed`.

No definition checks that $p$ lies in $[0, 1]$. A rate above one gives the failure arc a negative weight, which the relation refuses when it runs, and the [package checks](../../checks/test_refusals.py) require that refusal at a rate of $3/2$. They also require an error for a record with a symbol outside the response alphabet and for a record of 4000 symbols, which exceeds the limits of `std.strings`, and they require the empty record and a record of 2000 symbols to run.

The following block declares the rate, the session, and its run at $p = 1/4$.

```qvr
import interaction as K
import std.data as D

#! The probability that an attempt succeeds.
export signature AttemptRate
    define success() : Real !{}

#! The two outcomes of an attempt at a rate.
export module Outcomes(Q : AttemptRate)
    export define success() : Real !{} =
        Q.success()
    export define failure() : Real !{} =
        let p <- Q.success()
        return 1.0 - p

#! The attempts task with a model whose attempts succeed at the rate of `Q`.
export module Attempts(Q : AttemptRate) : K.Session
    module Odds = Outcomes(Q)
    export object Input : {offer, idle}
    export object Response : {failure, success, nothing}

    export relation answer [algebra=markov]
        input Input
        output Response
        state ready
        initial ready [weight=1.0]
        arc ready -> ready [labels=(offer, failure), weight=Odds.failure]
        arc ready -> ready [labels=(offer, success), weight=Odds.success]
        arc ready -> ready [labels=(idle, nothing), weight=1.0]
        final ready [weight=1.0]

    export relation task [algebra=markov]
        input Response
        output Input
        state open, closed
        initial open [weight=1.0]
        arc open -> open [labels=(failure, offer), weight=1.0]
        arc open -> closed [labels=(success, offer), weight=1.0]
        arc closed -> closed [labels=(nothing, idle), weight=1.0]
        final open [weight=1.0]
        final closed [weight=1.0]

#! Attempts that succeed with probability 1/4.
export module Quarter : AttemptRate
    export define success() : Real !{} =
        return 0.25

#! The attempts task's records and their probabilities at that rate.
export module AttemptRuns = K.Run(Attempts(Quarter))
```

## Examples

With a horizon of three, the task ends on the first attempt with probability $1/4$, on the second with $\frac34 \cdot \frac14 = 3/16$, and on the third with $(\frac34)^2 \cdot \frac14 = 9/64$, the geometric law of the first success. The remaining $(\frac34)^3 = 27/64$ is the truncated record of three failures, after which the task would offer a fourth attempt. The four records have total probability one. At $p = 1/2$ the same records have probabilities $1/2$, $1/4$ and, for three failures, $1/8$. A success followed by a failure, a failure followed by `nothing`, and a success followed by two failures cannot occur, and each has probability zero.

The property checks that the attempts task at $p = 1/4$ keeps the [obligation](../interaction.qvr.md#models) of a session. It evaluates the gap at every pair of words of one or two responses that differ in the last response and at every offered word of that length, and it requires a gap of exactly zero.

```qvr
module Records = K.Mass(AttemptRuns)

define attempts(record : String) : Real !{} =
    AttemptRuns.probability(record)

define every_record() : Real !{} =
    let records : D.List[String] = D.Cons("success nothing nothing", D.Cons("failure success nothing", D.Cons("failure failure success", D.Cons("failure failure failure", D.Nil))))
    Records.total(records)

test "the first success falls at a geometric position" [numbers=float64] =
    expect attempts("success nothing nothing") == 0.25 within 1e-15
    expect attempts("failure success nothing") == 0.1875 within 1e-15
    expect attempts("failure failure success") == 0.140625 within 1e-15

test "the rest of the mass is the truncated record, and the records sum to one" [numbers=float64] =
    expect attempts("failure failure failure") == 0.421875 within 1e-15
    expect every_record() == 1.0 within 1e-15

# Attempts that succeed with probability 1/2.
module Half : AttemptRate
    export define success() : Real !{} =
        return 0.5

module HalfRuns = K.Run(Attempts(Half))

test "the rate of the parameter module sets the law of the first success" [numbers=float64] =
    expect HalfRuns.probability("success nothing nothing") == 0.5 within 1e-15
    expect HalfRuns.probability("failure success nothing") == 0.25 within 1e-15
    expect HalfRuns.probability("failure failure failure") == 0.125 within 1e-15

test "a record the task cannot produce has probability zero" [numbers=float64] =
    expect attempts("success failure nothing") == 0.0 within 0
    expect attempts("failure nothing nothing") == 0.0 within 0
    expect attempts("success failure failure") == 0.0 within 0

module AttemptsObligation = K.Obligation(Attempts(Quarter))

# The gap of the obligation at words of one or two responses that differ in
# the last, against every offered word of that length.
define attempts_gap(length : Int, prefix : Int, first : Int, second : Int, offer : Int) : Real !{} =
    let ones = ["failure", "success", "nothing"]
    let twos = [["failure failure", "failure success", "failure nothing"], ["success failure", "success success", "success nothing"], ["nothing failure", "nothing success", "nothing nothing"]]
    let single = ["offer", "idle", "offer", "idle"]
    let pairs = ["offer offer", "offer idle", "idle offer", "idle idle"]
    if length == 1 then
        let short <- AttemptsObligation.gap(ones[first], ones[second], single[offer])
        return short
    else
        let long <- AttemptsObligation.gap(twos[prefix, first], twos[prefix, second], pairs[offer])
        return long

property "the attempts task keeps the obligation" [numbers=float64] forall (length : Int in [1, 2], prefix : Int in [0, 1, 2], first : Int in [0, 1, 2], second : Int in [0, 1, 2], offer : Int in [0, 1, 2, 3]) =
    expect attempts_gap(length, prefix, first, second, offer) == 0.0 within 0
```
