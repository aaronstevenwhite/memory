---
title: "Motor adaptation"
description: "Multirate state-space updates for motor adaptation, in which each process retains part of its state and learns from trial error."
---

When a force displaces a person's hand as they reach for a target, they learn over repeated trials to compensate for it. [Smith, Ghazizadeh, and Shadmehr (2006)](https://doi.org/10.1371/journal.pbio.0040179) explain the time course of that learning and of its loss by two processes that learn from the same error, one that learns and forgets quickly and one that does both slowly. This module gives their update for any number of processes.

## States, expression, and update

Let process $i$ have state $x_i$, retention $A_i$, and sensitivity to error $B_i$. On each trial the compensation expressed is the sum of the states, and each state is updated from the error $e$ of that trial,

$$y = \sum_i x_i, \qquad x_i' = A_i x_i + B_i e.$$

`Adaptation` is the signature of a realization of this model: `expression` returns $y$ from the states, `update` returns the new states, and `realize` maps the states $x_i$ of the processes to the realization's own states. `Parallel` is the realization above, in which the states are the $x_i$ themselves. `Cascade` is the realization described under [Multirate motor adaptation](#multirate-motor-adaptation), in which the first process is the fast one and each other state is translated by it. If the trial applies a perturbation $p$, the error is $e = p - y$, as in the Results of [Smith et al. (2006)](https://doi.org/10.1371/journal.pbio.0040179). On an error-clamp trial the apparatus guides the hand along a straight path, so that $e = 0$ and each state only decays.

The type checker establishes that the states, retentions, and sensitivities have one length. No operation restricts the coefficients, so the ranges $0 \leq A_i \leq 1$ and $B_i \geq 0$ that the model assumes are left to the caller.

## A schedule of trials

A `Trial` gives the perturbation and whether the trial is clamped. `Schedule(M)` runs a realization `M` on a fixed schedule: its `adapt` is a scan from the initial states, computing the error of each trial from the states before it. Row $k$ of its result holds the states after trial $k$. The compensation expressed on a trial is thus the expression of the previous row, or of the initial states on the first trial. On a clamped trial the perturbation is ignored. `Schedule(M).outputs` returns the compensation expressed on each trial. Since the states are real vectors, which no finite alphabet enumerates, the recurrence is stated as a scan. The scan is deterministic, and the module states no schedule whose states are noisy.

A schedule that depends on the responses, such as one that ends when compensation reaches a criterion, cannot be given as a fixed vector of trials, and is a task for [`interaction.runs`](../../../interaction/src/interaction/runs.qvr.md).

The block below defines `Adaptation`, `Parallel`, `Cascade`, `Trial`, and `Schedule`.

```qvr
#! A realization of the multi-rate model: how its states express compensation,
#! learn from an error, and correspond to the states of the processes.
export signature Adaptation
    define expression[n : Nat](states : Real[Fin n], retention : Real[Fin n], sensitivity : Real[Fin n]) : Real !{}
    define update[n : Nat](states : Real[Fin n], retention : Real[Fin n], sensitivity : Real[Fin n], error : Real) : Real[Fin n] !{}
    define realize[n : Nat](processes : Real[Fin n], sensitivity : Real[Fin n]) : Real[Fin n] !{}

#! The processes in parallel, each learning from the error.
export module Parallel : Adaptation
    export define expression[n : Nat](states : Real[Fin n], retention : Real[Fin n], sensitivity : Real[Fin n]) : Real !{} =
        return sum(states)
    export define update[n : Nat](states : Real[Fin n], retention : Real[Fin n], sensitivity : Real[Fin n], error : Real) : Real[Fin n] !{} =
        return retention * states + sensitivity * error
    export define realize[n : Nat](processes : Real[Fin n], sensitivity : Real[Fin n]) : Real[Fin n] !{} =
        return processes

#! The first process learns from the error; each other state z_i = x_i - r_i x_1,
#! with r_i = B_i / B_1, reads the first process and not the error.
export module Cascade : Adaptation
    export define expression[n : Nat](states : Real[Fin n], retention : Real[Fin n], sensitivity : Real[Fin n]) : Real !{} =
        let ratio = sensitivity / sensitivity[0]
        return sum(states) - states[0] + sum(ratio) * states[0]
    export define update[n : Nat](states : Real[Fin n], retention : Real[Fin n], sensitivity : Real[Fin n], error : Real) : Real[Fin n] !{} =
        let ratio = sensitivity / sensitivity[0]
        let fast = states[0]
        let taught = for i : Fin n. select(int(i) == 0, sensitivity[0] * error, 0.0)
        return retention * states + ratio * (retention - retention[0]) * fast + taught
    export define realize[n : Nat](processes : Real[Fin n], sensitivity : Real[Fin n]) : Real[Fin n] !{} =
        let ratio = sensitivity / sensitivity[0]
        let fast = processes[0]
        return for i : Fin n. select(int(i) == 0, fast, processes[i] - ratio[i] * fast)

export record Trial {perturbation : Real, clamped : Bool}

# The schedule is a deterministic scan. Noisy states would make it a
# marginalized chain, and a cell of a marginalized chain cannot call a
# computation such as `M.update`, so no noisy schedule is stated.
#! A realization run on a fixed schedule of trials.
export module Schedule(M : Adaptation)
    export define adapt[k : Nat, n : Nat](processes : Real[Fin n], retention : Real[Fin n], sensitivity : Real[Fin n], trials : Trial[Fin k]) : Real[Fin k, Fin n] !{} =
        let states <- M.realize[n](processes, sensitivity)
        let after <- scan(trials, states, current -> trial -> respond(current, trial))
        return after
    where
        define respond(current : Real[Fin n], trial : Trial) : Real[Fin n] !{} =
            let output <- M.expression[n](current, retention, sensitivity)
            let error = select(trial.clamped, 0.0, trial.perturbation - output)
            M.update[n](current, retention, sensitivity, error)

    export define outputs[k : Nat, n : Nat](processes : Real[Fin n], retention : Real[Fin n], sensitivity : Real[Fin n], trials : Trial[Fin k]) : Real[Fin k] !{} =
        let states <- adapt[k, n](processes, retention, sensitivity, trials)
        traverse(states, row -> expressed(row))
    where
        define expressed(row : Real[Fin n]) : Real !{} =
            M.expression[n](row, retention, sensitivity)
```

## Example

The tests use the multirate coefficients that [Smith et al. (2006)](https://doi.org/10.1371/journal.pbio.0040179) report in the legend of their Figure 3, $A = (0.59, 0.992)$ and $B = (0.21, 0.02)$, for two trials with a perturbation of 1 followed by one error-clamp trial. After the first trial the states are $(0.21, 0.02)$, so the second trial has error $0.77$, and the compensation that remains after the clamp is $635819/3125000 \approx 0.203$. The two tests check that the trials applied one at a time and the same schedule under `Schedule(Parallel).adapt` both give this value exactly. The value follows arithmetically from the update and these coefficients, and the tests do not fit the model to the data of the source.

The two properties check that `Cascade` expresses the same compensation as `Parallel` on every trial of a schedule of field and clamp trials, to within $10^{-12}$ on a grid of coefficients and initial states. The first does so for two processes over five trials. The second does so for three processes over four trials, so that the ratios of the cascade are summed over more than one translated state.

```qvr
define field_fixture() : Real !{} =
    let retention : Real[Fin 2] = [0.59, 0.992]
    let sensitivity : Real[Fin 2] = [0.21, 0.02]
    let first <- Parallel.update[2]([0.0, 0.0], retention, sensitivity, 1.0)
    let response <- Parallel.expression[2](first, retention, sensitivity)
    let second <- Parallel.update[2](first, retention, sensitivity, 1.0 - response)
    let clamped <- Parallel.update[2](second, retention, sensitivity, 0.0)
    Parallel.expression[2](clamped, retention, sensitivity)

test "reported motor coefficients under two field trials and a clamp" =
    expect field_fixture() == 635819/3125000 exactly

module ParallelSchedule = Schedule(Parallel)
module CascadeSchedule = Schedule(Cascade)

define scheduled_fixture() : Real !{} =
    let trials : Trial[Fin 3] = [{perturbation = 1.0, clamped = false}, {perturbation = 1.0, clamped = false}, {perturbation = 0.0, clamped = true}]
    let states <- ParallelSchedule.adapt[3, 2]([0.0, 0.0], [0.59, 0.992], [0.21, 0.02], trials)
    Parallel.expression[2](states[2], [0.59, 0.992], [0.21, 0.02])

test "a scan over the schedule gives the same compensation" =
    expect scheduled_fixture() == 635819/3125000 exactly

define realizations_gap(fast : Real, slow : Real, start : Real) : Real !{} =
    let trials : Trial[Fin 5] = [{perturbation = 1.0, clamped = false}, {perturbation = 1.0, clamped = false}, {perturbation = -1.0, clamped = false}, {perturbation = 0.0, clamped = true}, {perturbation = 0.0, clamped = true}]
    let retention = [fast, 0.992]
    let sensitivity = [0.21, slow]
    let parallel <- ParallelSchedule.outputs[5, 2]([start, -start], retention, sensitivity, trials)
    let cascade <- CascadeSchedule.outputs[5, 2]([start, -start], retention, sensitivity, trials)
    return max(abs(parallel - cascade))

property "the cascade realization expresses the same compensation as the parallel one" [numbers=float64] forall (fast : Real in [0.59, 0.8], slow : Real in [0.02, 0.1], start : Real in [0, 1]) =
    expect realizations_gap(fast, slow, start) == 0.0 within 1e-12

# Three processes, so that the ratios of the cascade are summed over more
# than one translated state.
define three_processes_gap(middle : Real, start : Real) : Real !{} =
    let trials : Trial[Fin 4] = [{perturbation = 1.0, clamped = false}, {perturbation = 1.0, clamped = false}, {perturbation = -1.0, clamped = false}, {perturbation = 0.0, clamped = true}]
    let retention = [0.59, middle, 0.992]
    let sensitivity = [0.21, 0.08, 0.02]
    let processes = [start, 0.5 * start, -start]
    let parallel <- ParallelSchedule.outputs[4, 3](processes, retention, sensitivity, trials)
    let cascade <- CascadeSchedule.outputs[4, 3](processes, retention, sensitivity, trials)
    return max(abs(parallel - cascade))

property "the two realizations agree at three processes" [numbers=float64] forall (middle : Real in [0.8, 0.95], start : Real in [0, 1]) =
    expect three_processes_gap(middle, start) == 0.0 within 1e-12
```

## Multirate motor adaptation

The two-state model of [Smith et al. (2006)](https://doi.org/10.1371/journal.pbio.0040179) maps $(x_f,x_s)$ directly to a vector of retained states, with retention $(A_f,A_s)$ and sensitivity $(B_f,B_s)$. The output $y=x_f+x_s$ is read before the update. The input is either a perturbation $p$, which gives the error $e=p-y$, or the intervention $do(e=0)$, and each state then becomes $x_i'=A_ix_i+B_ie$.

The update gives the same output trajectory as the source model, with probability one, for every schedule of disturbances and clamps, including tasks that switch phase on the basis of the previous response. The one-state model is the same update at dimension one. The gain-specific model of Equation 2 adds sign clipping and so does not have the same linear update.

A further exact equivalence holds for $B_f\ne 0$. Let $r=B_s/B_f$ and $z=x_s-rx_f$. Then $z'=A_sz+r(A_s-A_f)x_f$ and $y=(1+r)x_f+z$. The fast state still reads the teaching error directly, while the translated state $z$ reads the fast state and has no direct error term. This is the cascade realization of the same input-output law, which `Cascade` implements and a property in the [examples](#example) checks against `Parallel`.

No translation that keeps only $y$ preserves the outputs, even when every later trial is clamped. The states $(-1,1)$ and $(0,0)$ both express zero and then express distinct outputs if $A_s\ne A_f$. The workspace's [experiments example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/experiments.qvr.md) begins a response-contingent clamp schedule from the former pair and stops at the first observed rebound. The first test of the [example](#example) on this page uses the coefficients that the source reports for the parallel model in the legend of Figure 3, where they are labelled $A_1$, $B_1$, $A_2$, and $B_2$.

## References

- Smith, M. A., Ghazizadeh, A., & Shadmehr, R. (2006). Interacting adaptive processes with different timescales underlie short-term motor learning. *PLoS Biology*, 4(6), e179. [doi:10.1371/journal.pbio.0040179](https://doi.org/10.1371/journal.pbio.0040179)
