---
title: "Forgetting"
description: "Retention curves as a family with power, exponential, and two-store instances, the strength of a history of uses as a sum over its occurrences, and the base-level activation of ACT-R."
---

A memory weakens with the time since it was formed, and a model of forgetting must say how. Many models answer in two parts: a retention curve $r(t)$ gives what remains of one occurrence after a delay $t$, and a history of several occurrences has the strength $\sum_i r(t_i)$, since each occurrence leaves its own trace. This module states the first part as a family of curves and the second as one construction over any curve.

## Retention curves

`RetentionCurve` is the signature of a curve. Its family `Parameters` holds what a curve is fitted with, and `log_retention` gives $\log r(t)$ at a delay $t > 0$, where the logarithm keeps a long history from underflowing. The module gives four instances:

- `Power`: $r(t) = t^{-d}$ with the decay $d$ as its parameter;
- `Exponential`: $r(t) = e^{-a t}$ with the rate $a$ as its parameter;
- `MemoryChain`: the savings of the two-store Memory Chain Model of [Murre and Dros (2015)](https://doi.org/10.1371/journal.pone.0120644), as the equation for $Q(t)$ on their p. 18,
  $$Q(t) = \mu_1 e^{-a_1 t} + \frac{\mu_1 \mu_2}{a_1 - a_2}\big(e^{-a_2 t} - e^{-a_1 t}\big),$$
  with the parameters as a `Chain` record;
- `Readout(S)`: the readout of a linear two-store system `S` after a delay, described below.

None of the curves checks its parameters or the sign of the delay.

## Two stores

In the Memory Chain Model, a first store starts at $\mu_1$ and decays at rate $a_1$ while it transfers to a second store at rate $\mu_2$, and the second store decays at rate $a_2$. `TwoStores` is the signature of a system of two stores in which the first feeds the second. Its family `Params` holds the parameters and its family `Time` the intervals, while `initial` gives the initial strengths of the two stores, `advance` the strengths after an interval, and `readout` what a test reads from them.

`LinearStores` is the signature of a two-store system in real time whose advance over a delay $\Delta$ is multiplication by a transition matrix, and its instances define `advance` as that matrix applied to the strengths. `Consolidation` is the chain itself, whose transition has diagonal entries $e^{-a_1\Delta}$ and $e^{-a_2\Delta}$ and lower-left entry $\mu_2 (e^{-a_2\Delta} - e^{-a_1\Delta})/(a_1 - a_2)$, or $\mu_2 \Delta e^{-a_1 \Delta}$ at equal rates. `Parallel` is a pair of stores that decay independently from the amplitudes $\mu_1 - \mu_1\mu_2/(a_1 - a_2)$ and $\mu_1\mu_2/(a_1 - a_2)$. Both read out the sum of the two strengths, and `Readout(S)` is the retention curve of a linear system `S`, that is, its readout after a delay.

The simplified model of Complementary Learning Systems (CLS) of [McClelland et al. (1995)](https://doi.org/10.1037/0033-295X.102.3.419) has the same two stores, a hippocampal strength $H$ and a cortical strength $S$, but its update is not linear: a day maps them to $H' = (1 - D_h) H$ and $S' = (1 - D_c - C H) S + C H$, so that what the hippocampus transfers depends on both strengths. `Complementary` is this model, with intervals counted in days. Its readout is that of their Eqs. 6–9: the hippocampal trace answers with probability $R_h H$, the cortical trace answers after a failure with probability $R_c S$, and a guess after both fail is correct with probability $b_p$.

`Course(S)` runs any two-store system over a schedule of intervals, and gives its strengths and readout after two intervals with the first store intact or removed between them, where removal models a lesion of the first store.

Two laws hold for both linear systems, and the properties below check them at the delays that they list: (i) the transitions over successive delays compose to the transition over their sum; and (ii) the readout of either system is the printed curve $Q(t)$. Because of the second law, the aggregate curve cannot distinguish a transfer between stores from independent decay.

Two further laws hold for every two-store system, and properties check them for all three systems at listed intervals. First, advancing by two intervals in turn equals advancing by their sum, on real delays for the linear systems and on whole days for CLS. Second, without the first store the second evolves alone, decaying by $e^{-a_2 t}$ in the linear systems and by $(1 - D_c)^t$ in CLS. The transition of `Consolidation` is also checked against an independent route, a Runge-Kutta solution of the linear equation $\dot r_1 = -a_1 r_1$, $\dot r_2 = \mu_2 r_1 - a_2 r_2$.

## The strength of a history

`History(R)` turns a curve `R` into the strength of a history of uses at delays $t_1, \ldots, t_N$: `History(R).strength` is $\log \sum_i r(t_i)$, computed as a log-sum-exp of the terms $\log r(t_i)$. Its law is that the strengths of separate uses add: the strength of two histories together is the log of the sum of their exponentiated strengths. A property checks this law on a grid of delays for the `Power` curve and another for the `Exponential` curve. A history with no uses has strength $-\infty$, the logarithm of an empty sum.

In ACT-R ([Anderson et al., 2004](https://doi.org/10.1037/0033-295X.111.4.1036)), a fact that was used at delays $t_1, \ldots, t_N$ has base-level activation

$$A = \log \sum_{i=1}^{N} t_i^{-d},$$

which is the strength of the history under the `Power` curve. `base_level` computes $A$ from a vector of ages and the decay, through `History(Power)`. The ages must be positive, and `base_level` does not check them: an age of zero gives $+\infty$ when $d > 0$, and a negative age has no real logarithm. The activation that ACT-R adds for the current context is not included.

The following block defines the signatures, the instances, `Course`, `Readout`, `History`, and `base_level`.

```qvr
import std.data as D
import std.ode as O
import std.weights as Weights

#! The parameters of the Memory Chain Model.
export record Chain {mu1 : Real, a1 : Real, mu2 : Real, a2 : Real}

#! What remains of one occurrence after a delay, as a logarithm.
export signature RetentionCurve
    family Parameters : Type
    define log_retention(parameters : Parameters, age : Real) : Real !{}

#! r(t) = t^(-d).
export module Power : RetentionCurve
    export family Parameters : Type = Real
    export define log_retention(parameters : Real, age : Real) : Real !{} =
        return -parameters * log(age)

#! r(t) = exp(-a t).
export module Exponential : RetentionCurve
    export family Parameters : Type = Real
    export define log_retention(parameters : Real, age : Real) : Real !{} =
        return -parameters * age

#! The savings Q(t) printed by Murre and Dros (2015, p. 18).
export module MemoryChain : RetentionCurve
    export family Parameters : Type = Chain
    export define log_retention(parameters : Chain, age : Real) : Real !{} =
        let p = parameters
        return log(p.mu1 * exp(-p.a1 * age) + p.mu1 * p.mu2 * (exp(-p.a2 * age) - exp(-p.a1 * age)) / (p.a1 - p.a2))

#! A system of two stores, by its initial state and its transition over a delay.
#! Two stores, the first feeding the second: the initial strengths, the
#! strengths after an interval, and what a test reads from them.
export signature TwoStores
    family Params : Type
    family Time : Type
    define initial(p : Params) : Real[Fin 2] !{}
    define advance(p : Params, state : Real[Fin 2], interval : Time) : Real[Fin 2] !{}
    define readout(p : Params, state : Real[Fin 2]) : Real !{}

#! A two-store system in real time whose advance is a linear map.
export signature LinearStores
    include TwoStores
    family Time : Type = Real
    define transition(p : Params, interval : Real) : Real[Fin 2, Fin 2] !{}

#! The first store decays at a1 and transfers to the second at mu2; the second decays at a2.
export module Consolidation : LinearStores
    export family Params : Type = Chain
    export family Time : Type = Real
    export define initial(p : Chain) : Real[Fin 2] !{} =
        return [p.mu1, 0.0]
    export define transition(p : Chain, interval : Real) : Real[Fin 2, Fin 2] !{} =
        let c <- transfer()
        return [[exp(-p.a1 * interval), 0.0], [c, exp(-p.a2 * interval)]]
    where
        define transfer() : Real !{} =
            if p.a1 == p.a2 then
                return p.mu2 * interval * exp(-p.a1 * interval)
            else
                return p.mu2 * (exp(-p.a2 * interval) - exp(-p.a1 * interval)) / (p.a1 - p.a2)
    export define advance(p : Chain, state : Real[Fin 2], interval : Real) : Real[Fin 2] !{} =
        let step <- transition(p, interval)
        return matmul(step, state)
    export define readout(p : Chain, state : Real[Fin 2]) : Real !{} =
        return sum(state)

#! Two stores that decay independently from the translated amplitudes.
export module Parallel : LinearStores
    export family Params : Type = Chain
    export family Time : Type = Real
    export define initial(p : Chain) : Real[Fin 2] !{} =
        let second = p.mu1 * p.mu2 / (p.a1 - p.a2)
        return [p.mu1 - second, second]
    export define transition(p : Chain, interval : Real) : Real[Fin 2, Fin 2] !{} =
        return [[exp(-p.a1 * interval), 0.0], [0.0, exp(-p.a2 * interval)]]
    export define advance(p : Chain, state : Real[Fin 2], interval : Real) : Real[Fin 2] !{} =
        let step <- transition(p, interval)
        return matmul(step, state)
    export define readout(p : Chain, state : Real[Fin 2]) : Real !{} =
        return sum(state)

#! The parameters of the simplified model of McClelland et al. (1995): the
#! hippocampal decay D_h, the consolidation gain C, the cortical decay D_c,
#! the initial strengths H(0) and S(0), the retrieval probabilities R_h and
#! R_c, and the probability b_p that a guess is correct.
export record Simplified {hippocampal_decay : Real, transfer : Real, cortical_decay : Real, hippocampus : Real, cortex : Real, hippocampal_recall : Real, cortical_recall : Real, guess : Real}

object Trial : FinSet 1
object Outcome : Bool
object Route : FinSet 3

# Eqs. 6 to 9: the hippocampal trace answers, or else the cortical trace, or
# else a guess that is correct with probability b_p.
program respond(h : Real, s : Real, guess : Real, correct : Bool) : Trial -> Outcome
    let routes = [h, (1.0 - h) * s, (1.0 - h) * (1.0 - s)]
    marginalize route : Route <- Categorical(probs=routes)
        let chances = [1.0, 1.0, guess]
        let chance = chances[route]
        observe correct <- Bernoulli(probs=chance)
    return correct

define answered(h : Real, s : Real, guess : Real) : Bool * LogWeight !{} =
    handle score with Weights.weigh[Bool] in
        respond(h, s, guess, true)

#! The simplified Complementary Learning Systems model: a day updates
#! H' = (1 - D_h) H and S' = (1 - D_c - C H) S + C H, and an interval is a
#! number of days.
export module Complementary : TwoStores
    export family Params : Type = Simplified
    export family Time : Type = Int
    export define initial(p : Simplified) : Real[Fin 2] !{} =
        return [p.hippocampus, p.cortex]
    export define advance(p : Simplified, state : Real[Fin 2], interval : Int) : Real[Fin 2] !{} =
        let days <- D.range(0, interval)
        D.fold_left[Int, Real[Fin 2]](day, state, days)
    where
        define day(current : Real[Fin 2], t : Int) : Real[Fin 2] !{} =
            let h = current[0]
            return [(1.0 - p.hippocampal_decay) * h, (1.0 - p.cortical_decay - p.transfer * h) * current[1] + p.transfer * h]
    export define readout(p : Simplified, state : Real[Fin 2]) : Real !{} =
        let run <- answered(p.hippocampal_recall * state[0], p.cortical_recall * state[1], p.guess)
        return exp(weight_value(run[1]))

#! The course of a two-store system: its strengths over a schedule, and its
#! strengths and readout after a delay with the first store intact or removed.
export module Course(S : TwoStores)
    #! The strengths after each of successive intervals.
    export define scheduled[k : Nat](p : S.Params, intervals : S.Time[Fin k]) : Real[Fin k, Fin 2] !{} =
        let start <- S.initial(p)
        scan(intervals, start, state -> interval -> step(state, interval))
    where
        define step(state : Real[Fin 2], interval : S.Time) : Real[Fin 2] !{} =
            S.advance(p, state, interval)

    #! The strengths after `before` and then `after`, with the first store
    #! removed at `before` unless `intact` holds.
    export define strengths(p : S.Params, before : S.Time, after : S.Time, intact : Bool) : Real[Fin 2] !{} =
        let start <- S.initial(p)
        let held <- S.advance(p, start, before)
        let first = select(intact, held[0], 0.0)
        S.advance(p, [first, held[1]], after)

    #! The readout of those strengths.
    export define tested(p : S.Params, before : S.Time, after : S.Time, intact : Bool) : Real !{} =
        let kept <- strengths(p, before, after, intact)
        S.readout(p, kept)

#! The retention curve of a linear two-store system: its readout after a delay.
export module Readout(S : LinearStores) : RetentionCurve
    export family Parameters : Type = S.Params
    export define log_retention(parameters : S.Params, age : Real) : Real !{} =
        let start <- S.initial(parameters)
        let held <- S.advance(parameters, start, age)
        let read <- S.readout(parameters, held)
        return log(read)

#! The strength of a history of uses: log of the sum of the retention of each.
export module History(R : RetentionCurve)
    export define strength[k : Nat](parameters : R.Parameters, ages : Real[Fin k]) : Real !{} =
        let terms <- traverse(ages, age -> term(age))
        return logsumexp_over(terms, value -> value)
    where
        define term(age : Real) : Real !{} =
            R.log_retention(parameters, age)

module PowerHistory = History(Power)

export define base_level[k : Nat](ages : Real[Fin k], decay : Real) : Real !{} =
    PowerHistory.strength[k](decay, ages)
```

## Examples

The first test checks base-level activation for uses 1 and 4 units ago with $d = 1/2$, where $A = \log(1 + 1/2)$, to within $10^{-14}$ in double precision, and that a fact with no uses has activation $-\infty$. The properties check the laws stated above on grids of values in double precision, and thus support them at the points of those grids.

The two-store laws use the parameters $\mu_1 = 0.6$, $a_1 = 0.3$, $\mu_2 = 0.1$, and $a_2 = 0.02$ at delays from $1/2$ to 20, illustrative values in the region $a_1 > a_2$, $0 \leq \mu_2 \leq a_1 - a_2$ where both amplitudes of `Parallel` are nonnegative. The CLS tests use the [Winocur (1990)](https://doi.org/10.1016/0166-4328%2890%2990012-4) row of Table 1 of [McClelland et al. (1995)](https://doi.org/10.1037/0033-295X.102.3.419) (their Fig. 1a), with $R_h = R_c = 1$ and $b_p = 1/2$. One test checks the first two days, worked by hand. Another checks the cortical strength and the probability of a correct response ten days after a lesion or a sham operation on days 0, 2, 5, and 10, against the closed form for the cortical strength. These tests check the equations at the parameters of Table 1, and Fig. 1a is not reproduced exactly. Read off the figure, the lesioned curve agrees with the computed values to within about $.03$, and the sham curve lies above them, by about $.08$ at days 0 and 2 and about $.04$ at day 10.

```qvr
module ExponentialHistory = History(Exponential)
module Transfer = Readout(Consolidation)
module Independent = Readout(Parallel)

define two_uses() : Real !{} =
    base_level[2]([1.0, 4.0], 0.5)

define unused(decay : Real) : Bool !{} =
    let never : Real[Fin 0] = []
    let level <- base_level[0](never, decay)
    return level == log(0.0)

test "two earlier uses contribute distinct decayed strengths" [numbers=float64] =
    expect two_uses() == 0.4054651081081644 within 1e-14
    expect unused(0.5)

define power_split(a : Real, b : Real, c : Real, d : Real) : Real !{} =
    let together <- PowerHistory.strength[3](d, [a, b, c])
    let first <- PowerHistory.strength[1](d, [a])
    let rest <- PowerHistory.strength[2](d, [b, c])
    return exp(together) - exp(first) - exp(rest)

define exponential_split(a : Real, b : Real, c : Real, rate : Real) : Real !{} =
    let together <- ExponentialHistory.strength[3](rate, [a, b, c])
    let first <- ExponentialHistory.strength[2](rate, [a, b])
    let rest <- ExponentialHistory.strength[1](rate, [c])
    return exp(together) - exp(first) - exp(rest)

property "the strengths of separate uses add under the power curve" [numbers=float64] forall (a : Real in [1/2, 3], b : Real in [1, 10], c : Real in [2, 40], d : Real in [1/4, 1/2, 1]) =
    expect power_split(a, b, c, d) == 0.0 within 1e-12

property "the strengths of separate uses add under the exponential curve" [numbers=float64] forall (a : Real in [1/2, 3], b : Real in [1, 10], c : Real in [2, 40], rate : Real in [1/10, 1]) =
    expect exponential_split(a, b, c, rate) == 0.0 within 1e-12

define chain() : Chain !{} =
    return {mu1 = 0.6, a1 = 0.3, mu2 = 0.1, a2 = 0.02}

define composed_gap(module S : LinearStores with family Params = Chain, s : Real, t : Real) : Real !{} =
    let p <- chain()
    let first <- S.transition(p, s)
    let second <- S.transition(p, t)
    let whole <- S.transition(p, s + t)
    let gap = abs(matmul(second, first) - whole)
    return max(for i : Fin 2. max(gap[i]))

define readout_gap(module R : RetentionCurve with family Parameters = Chain, t : Real) : Real !{} =
    let p <- chain()
    let read <- R.log_retention(p, t)
    let printed <- MemoryChain.log_retention(p, t)
    return exp(read) - exp(printed)

property "transitions over successive delays compose to the transition over their sum" [numbers=float64] forall (s : Real in [1/2, 3, 20], t : Real in [1, 7]) =
    expect composed_gap(Consolidation, s, t) == 0.0 within 1e-12
    expect composed_gap(Parallel, s, t) == 0.0 within 1e-12

property "either two-store system reads out the printed curve" [numbers=float64] forall (t : Real in [1/2, 1, 3, 7, 20]) =
    expect readout_gap(Transfer, t) == 0.0 within 1e-12
    expect readout_gap(Independent, t) == 0.0 within 1e-12

# The two stores as dr1 = -a1 r1, dr2 = mu2 r1 - a2 r2, integrated by
# fourth-order Runge-Kutta in 200 steps.
define flowed(t : Real) : Real[Fin 2] !{} =
    let p <- chain()
    let a : Real[Fin 2, Fin 2] = [[-p.a1, 0.0], [p.mu2, -p.a2]]
    let f <- O.linear_field[2](a, [0.0, 0.0])
    let ts = for k : Fin 201. t * real(int(k)) / 200.0
    let path <- O.rk4[2, 201](f, [p.mu1, 0.0], ts)
    return path[200]

define stepped(t : Real) : Real[Fin 2] !{} =
    let p <- chain()
    let start <- Consolidation.initial(p)
    let step <- Consolidation.transition(p, t)
    return matmul(step, start)

property "the transition of the store chain is the flow of the two-store equation" [numbers=float64] forall (t : Real in [1, 5]) =
    expect flowed(t) == stepped(t) within 1e-10

# The Winocur (1990) row of Table 1 of McClelland et al. (1995), with
# R_h = R_c = 1 and b_p = 1/2 for a choice between two foods.
define winocur() : Simplified !{} =
    return {hippocampal_decay = 0.25, transfer = 0.4, cortical_decay = 0.075, hippocampus = 0.9, cortex = 0.1, hippocampal_recall = 1.0, cortical_recall = 1.0, guess = 0.5}

module ComplementaryCourse = Course(Complementary)

define after_days(days : Int) : Real[Fin 2] !{} =
    let p <- winocur()
    let start <- Complementary.initial(p)
    Complementary.advance(p, start, days)

define day_gap(first : Int, second : Int) : Real !{} =
    let p <- winocur()
    let start <- Complementary.initial(p)
    let once <- Complementary.advance(p, start, first)
    let twice <- Complementary.advance(p, once, second)
    let whole <- Complementary.advance(p, start, first + second)
    return max(abs(twice - whole))

# Winocur lesioned on day 0, 2, 5 or 10 after the demonstration, or gave
# a sham operation, and tested ten days after surgery: the cortical
# strength and the probability of a correct choice at test.
define days() : Int[Fin 4] !{} =
    return [0, 2, 5, 10]

define cortex(lesion : Int, sham : Bool) : Real !{} =
    let p <- winocur()
    let kept <- ComplementaryCourse.strengths(p, lesion, 10, sham)
    return kept[1]

define correct(lesion : Int, sham : Bool) : Real !{} =
    let p <- winocur()
    ComplementaryCourse.tested(p, lesion, 10, sham)

define cortex_curve(sham : Bool) : Real[Fin 4] !{} =
    let lesions <- days()
    traverse(lesions, lesion -> cortex(lesion, sham))

define correct_curve(sham : Bool) : Real[Fin 4] !{} =
    let lesions <- days()
    traverse(lesions, lesion -> correct(lesion, sham))

# H' = (1 - 1/4) 0.9 and S' = (1 - 0.075 - 0.4 0.9) 0.1 + 0.4 0.9, then once more.
test "the CLS day update" [numbers=float64] =
    expect after_days(0) == [0.9, 0.1] within 0
    expect after_days(1) == [0.675, 0.4165] within 1e-15
    expect after_days(2) == [0.50625, 0.5428075] within 1e-15

property "CLS updates over successive intervals compose to the update over their sum" [numbers=float64] forall (first : Int in [0, 1, 3], second : Int in [0, 2, 7]) =
    expect day_gap(first, second) == 0.0 within 1e-15

test "Winocur 1990 against the closed form for the cortical strength" [numbers=float64] =
    expect cortex_curve(false) == [0.04585823414247369, 0.24892193429290788, 0.27973531362324533, 0.23054996497119953] within 1e-12
    expect cortex_curve(true) == [0.5027449688858935, 0.44746650741590066, 0.36801613779327735, 0.25730947326126685] within 1e-12
    expect correct_curve(false) == [0.5229291170712368, 0.6244609671464539, 0.6398676568116226, 0.6152749824855998] within 1e-12
    expect correct_curve(true) == [0.7639734647719983, 0.7316092641452346, 0.6878085401623806, 0.6297145897100306] within 1e-12

# With the first store removed, the second evolves alone: it decays by
# e^(-a2 t) in the linear systems and by (1 - D_c)^t in CLS.
define chain_alone(module S : LinearStores with family Params = Chain, t : Real) : Real !{} =
    let p <- chain()
    let kept <- S.advance(p, [0.0, 0.5], t)
    return abs(kept[0]) + abs(kept[1] - 0.5 * exp(-p.a2 * t))

define cls_alone(days : Int) : Real !{} =
    let p <- winocur()
    let kept <- Complementary.advance(p, [0.0, 0.5], days)
    return abs(kept[0]) + abs(kept[1] - 0.5 * exp(real(days) * log(1.0 - p.cortical_decay)))

property "without the first store the second evolves alone" [numbers=float64] forall (t : Real in [1/2, 3, 20], days : Int in [1, 4, 12]) =
    expect chain_alone(Consolidation, t) == 0.0 within 1e-15
    expect chain_alone(Parallel, t) == 0.0 within 1e-15
    expect cls_alone(days) == 0.0 within 1e-15
```

## References

- Anderson, J. R., Bothell, D., Byrne, M. D., Douglass, S., Lebiere, C., & Qin, Y. (2004). An integrated theory of the mind. *Psychological Review*, 111(4), 1036–1060. [doi:10.1037/0033-295X.111.4.1036](https://doi.org/10.1037/0033-295X.111.4.1036)
- McClelland, J. L., McNaughton, B. L., & O’Reilly, R. C. (1995). Why there are complementary learning systems in the hippocampus and neocortex: Insights from the successes and failures of connectionist models of learning and memory. *Psychological Review*, 102(3), 419–457. [doi:10.1037/0033-295X.102.3.419](https://doi.org/10.1037/0033-295X.102.3.419)
- Murre, J. M. J., & Dros, J. (2015). Replication and analysis of Ebbinghaus’ forgetting curve. *PLOS ONE*, 10(7), e0120644. [doi:10.1371/journal.pone.0120644](https://doi.org/10.1371/journal.pone.0120644)
- Winocur, G. (1990). Anterograde and retrograde amnesia in rats with dorsal hippocampal or dorsomedial thalamic lesions. *Behavioural Brain Research*, 38(2), 145–154. [doi:10.1016/0166-4328(90)90012-4](https://doi.org/10.1016/0166-4328%2890%2990012-4)
