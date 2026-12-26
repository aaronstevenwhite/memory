---
title: "Interfaces between cognitive models"
description: "Clocks and their order law, events with occurrence and availability times, and processes evaluated on the history available at a time."
---

Two cognitive models must share some conventions before the output of one can be the input of the other. Models of parsing, memory, and vision represent different things, but each receives information over time and produces something that others can use. This module states a clock and a distinction between when something happened and when it became known, on which such models must agree.

## Events and availability

An `Event` records when something occurred, when it became available to the model, and what it was. The two times differ, for instance, when a memory of an earlier event is retrieved. The times of an event are those of a [`Timeline`](https://github.com/quivers-dev/timeseries/blob/main/packages/clocks/src/clocks/timelines.qvr.md) of the `clocks` package: a type of times and an operation `before` that states whether one time is at or before another. `Payload` is the signature of what events report.

Every instance of `Timeline` must order its times as a [total preorder](https://en.wikipedia.org/wiki/Total_preorder), that is, `before` must be reflexive, total, and transitive. `EventPrefix.earlier` and the `Admitted` module of [`cognitive_interface.finite`](cognitive_interface/finite.qvr.md) assume this law, and the functor `Order` of `clocks.timelines` counts its failures.

The prefix of a history $h$ at time $t$ is the list of its events that are available at $t$,

$$h|_t = \{ e \in h : \mathrm{available}(e) \leq t \},$$

in their original order. For instance, a report that describes time 0 and arrives at time 2 first enters the history available to the model at time 2, and both of its times are preserved. The prefix consults only the availability time, and it applies whatever relation the clock gives without checking that the relation is an order. That check is `Order`.

## Processes

A process evaluates the part of a history that is available at a time. Given a restriction of histories to times and an evaluator $F$, the process's output at $t$ is

$$F(t,\, h|_t).$$

When two histories have the same restriction at $t$, a process thus gives the same output at $t$ for each. This is a statement about the restriction: it bears on a model only if that restriction removes the information that becomes available after $t$. Since a process accepts any restriction, the history can be a list of events, a sampled signal, or a continuous signal.

## Composing history restrictions

The `HistoryCut` signature declares the time and history types of an instance and the operations `earlier` and `restrict`. `earlier` selects the earlier of two times in the instance's clock. The signature requires two restrictions to give the same history as one restriction to the earlier time,

$$\mathrm{restrict}(s, \mathrm{restrict}(t, h)) = \mathrm{restrict}(\mathrm{earlier}(s, t), h).$$

For a list filtered by availability on a totally ordered clock, a report survives both cuts exactly when it is available at the earlier time, and so the two sides retain the same events in the same order. An instance for another representation states the domain of times on which its clock is valid and interprets the equation on that domain.

The equation is the law of the signature. When Quivers loads an instance whose carriers are finite and enumerable, it checks the equation exhaustively, and for an instance over real time it tests the equation at generated times and histories.

`EventPrefix(K, V)` is the instance for lists of events: its histories are lists of events with times of the clock `K` and values of `V`, its restriction is the prefix above, and its `earlier` is the earlier of two times under `K.before`. `Observe` takes any instance of `HistoryCut`, and the `at` operation of the resulting module restricts a history to a time with the instance's restriction and then evaluates the result with the evaluator that the caller passes. The instance determines which fields are available at a time, and whether readouts at different times agree depends on the evaluator. The next block declares the signatures, the instance for events, and `Observe`.

```qvr
import clocks.timelines as TL
import std.data as D

#! What an event reports.
export signature Payload
    family Value : Type

export family Event[T : Type, A : Type] : Type = { occurred : T, available : T, value : A }

export signature HistoryCut
    family Time : Type
    family History : Type
    define earlier(s : Time, t : Time) : Time !{}
    define restrict(through : Time, history : History) : History !{}
    equations
        cut_twice : restrict(s, restrict(t, h)) = restrict(earlier(s, t), h)

#! Lists of events, cut to the events available by a time, in order.
export module EventPrefix(K : TL.Timeline, V : Payload) : HistoryCut
    export family Time : Type = K.Time
    export family History : Type = D.List[Event[K.Time, V.Value]]

    export define earlier(s : K.Time, t : K.Time) : K.Time !{} =
        let first <- K.before(s, t)
        if first then
            return s
        else
            return t

    export define restrict(through : K.Time, history : D.List[Event[K.Time, V.Value]]) : D.List[Event[K.Time, V.Value]] !{} =
        D.filter[Event[K.Time, V.Value]](ready, history)
    where
        define ready(event : Event[K.Time, V.Value]) : Bool !{} =
            K.before(event.available, through)

#! A process: the evaluation of the history available at a time.
export module Observe(H : HistoryCut)
    export define at[L : Type](evaluate : H.Time * H.History -> L !{}, through : H.Time, history : H.History) : L !{} =
        let inputs <- H.restrict(through, history)
        evaluate(through, inputs)
```

The [example of active perception](cognitive_interface/examples/active_perception.qvr.md) applies these definitions to a list of reports and to a continuous signal, and its tests check the equation on cuts of each and the order law of real time. [`cognitive_interface.finite`](cognitive_interface/finite.qvr.md) connects a model to an experiment.
