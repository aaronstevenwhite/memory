---
title: "Savings and temporal distinctiveness"
description: "The Memory Chain Model and the savings functional of Murre and Dros (2015), and the recall summaries of SIMPLE in Appendix Table A1 of Brown et al. (2007), each checked against an independent route."
---

A forgetting curve reports one number at each retention interval, and models that store different things can produce the same curve. This page works two rows of the coverage table for [forgetting](../../../../packages/memory_mechanisms/src/memory_mechanisms/coverage/forgetting.qvr.md). For the Memory Chain Model and the savings measure of [Murre and Dros (2015)](https://doi.org/10.1371/journal.pone.0120644), the curve does not distinguish transfer between stores from independent decay, and the savings of averaged costs differs from the average of savings. For SIMPLE ([Brown et al., 2007](https://doi.org/10.1037/0033-295X.114.3.539)), forgetting arises from the ages of unchanged traces. Each section gives the derivation and then the block that tests it against the tables of the source.

## Murre and Dros 2015

Murre and Dros compare several aggregate curves, including a power function of positive time with an optional step after one day and a two-store Memory Chain Model (MCM). For the MCM, let the state of the two stores start at $(\mu_1,0)$, with decay rates $a_1,a_2$ and transfer $\mu_2$ from the first store to the second. Over an interval $\Delta$, the state transition is a matrix read whose diagonal entries are $e^{-a_1\Delta}$ and $e^{-a_2\Delta}$ and whose lower-left entry is $c(\Delta)=\mu_2(e^{-a_2\Delta}-e^{-a_1\Delta})/(a_1-a_2)$. For equal rates, the coefficient is $\mu_2\Delta e^{-a_1\Delta}$. The sum of the two states gives the reported savings curve.

At unequal rates, the two exponential amplitudes of that sum are $(\mu_1-\mu_1\mu_2/(a_1-a_2),\mu_1\mu_2/(a_1-a_2))$, and both are nonnegative if $a_1>a_2$ and $0\le\mu_2\le a_1-a_2$. In that region, a pair of independently decaying stores with those amplitudes produces the same curve, which explains the matching fits in Table 5, since the aggregate curve cannot distinguish a transfer between stores from independent decay. An intervention on one store would distinguish them, but it requires the states themselves. The optional one-day step adds an offset to the power curve that applies at one day and beyond. Its fit varies across data sets, and the experiment does not identify the cause of the deviation ([Murre and Dros, 2015, pp. 15–21, Tables 4–5 and Figs. 2–4](https://doi.org/10.1371/journal.pone.0120644)).

The following block reads the curves of [`memory_mechanisms.forgetting`](../../../../packages/memory_mechanisms/src/memory_mechanisms/forgetting.qvr.md) at the MCM rows of Table 5 and the seven retention intervals of Tables 1 to 3. The intervals are 20 min, 1 h, 9 h, and 1, 2, 6, and 31 days. [Murre and Dros (2015, p. 5)](https://doi.org/10.1371/journal.pone.0120644) state that they used 19 min, 63 min, and 8.75 h as the first three intervals for the Ebbinghaus data in their graphs, tables, and fits. The Ebbinghaus column of the MCM rows of Table 5 is nevertheless reproduced at 20 min, 1 h, and 9 h, where a least-squares fit rounds to the printed parameters and its deviation to the printed $.00469$, and so the block uses these intervals for all four studies.

Four properties check, to within $10^{-12}$, that the store chain and the independent stores give the printed form of the MCM and that transitions over successive intervals compose, and, to within $10^{-10}$, that the transition is the flow of the two-store equation under a fourth-order Runge-Kutta integration. Two tests pin the curves themselves at the printed parameters and the seven intervals, to within $10^{-12}$, one for the Dros column of the MCM rows of Table 5 and one for the Ebbinghaus, Mack, and Seitz columns, and the host check `checks/test_forgetting_references.py` recomputes the pinned values at 40 digits. The curves are pinned because the printed deviation cannot distinguish neighboring values of a parameter in its last printed digit, since the fit is at its minimum.

Further tests compare the fitted curves with the squared deviations and the amplitudes that Table 5 prints, with a tolerance of $1.5 \times 10^{-3}$ on the amplitudes, which allows for the three significant digits of the printed parameters. The tolerance on the deviation is $10^{-5}$ for the Ebbinghaus column and $10^{-4}$ for the other three columns, whose printed deviations lie below the least-squares minimum for the savings as printed in Table 3 at these intervals. The last test of the group removes the first store after one hour, which gives a readout one day later of about $.197$ under transfer and $.275$ under independent decay.

```qvr
import std.ode as O
import memory_mechanisms.forgetting as F
import memory_mechanisms.choice as C

family Study : Type
    constructor Ebbinghaus : Study
    constructor Mack : Study
    constructor Seitz : Study
    constructor Dros : Study

# The MCM rows of Table 5, fitted with time in seconds.
define fitted(study : Study) : F.Chain !{} =
    case study
        Ebbinghaus =>
            return {mu1 = 0.704, a1 = 0.000319, mu2 = 0.000145, a2 = 0.000000179}
        Mack =>
            return {mu1 = 0.639, a1 = 0.000296, mu2 = 0.00015, a2 = 0.0000000799}
        Seitz =>
            return {mu1 = 0.57, a1 = 0.000457, mu2 = 0.000213, a2 = 0.000000122}
        Dros =>
            return {mu1 = 0.563, a1 = 0.000353, mu2 = 0.000188, a2 = 0.000001}

module Transfer = F.Readout(F.Consolidation)
module Independent = F.Readout(F.Parallel)

# The retention intervals of Tables 1 to 3 in seconds, as increments:
# 20 min, 1 h, 9 h, 1, 2, 6 and 31 days. Murre and Dros (p. 5) report 19
# min, 63 min and 8.75 h for the Ebbinghaus fits, but the Ebbinghaus column
# of the MCM rows of Table 5 is the least-squares fit at these intervals: refitted at
# them, its optimum rounds to the printed parameters and its squared
# deviation to the printed .00469, while at 19 min, 63 min and 8.75 h the
# printed parameters give .00476 and the optimum moves to mu1 = .684.
define increments() : Real[Fin 7] !{} =
    return [1200.0, 2400.0, 28800.0, 54000.0, 86400.0, 345600.0, 2160000.0]

define elapsed(interval : Int) : Real !{} =
    let steps <- increments()
    let totals = cumsum(steps)
    return totals[interval]

# The retention of a curve at its own parameters after the given interval.
define curve(module M : F.RetentionCurve, p : M.Parameters, interval : Int) : Real !{} =
    let t <- elapsed(interval)
    let r <- M.log_retention(p, t)
    return exp(r)

# Each curve read at the MCM parameters of a study's column: the printed form of the MCM,
# the store chain read through its transition, and independent stores.
define printed(study : Study, interval : Int) : Real !{} =
    let p <- fitted(study)
    curve(F.MemoryChain, p, interval)

define transferred(study : Study, interval : Int) : Real !{} =
    let p <- fitted(study)
    curve(Transfer, p, interval)

define independent(study : Study, interval : Int) : Real !{} =
    let p <- fitted(study)
    curve(Independent, p, interval)

define printed_curve(study : Study) : Real[Fin 7] !{} =
    traverse(for i : Fin 7. int(i), i -> printed(study, i))

# A linear two-store system at the MCM parameters of a study's column: its readout over the
# retention intervals, and after a lesion of store 1.
module Studied(S : F.LinearStores with family Params = F.Chain)
    module Run = F.Course(S)
    export define scheduled(study : Study, interval : Int) : Real !{} =
        let p <- fitted(study)
        let steps <- increments()
        let states <- Run.scheduled[7](p, steps)
        S.readout(p, states[interval])
    export define lesioned(study : Study, before : Real, after : Real) : Real !{} =
        let p <- fitted(study)
        Run.tested(p, before, after, false)

module TransferCourse = Studied(F.Consolidation)
module IndependentCourse = Studied(F.Parallel)

property "the store chain read through its transition matrix gives the printed MCM curve" [numbers=float64] forall (study : Study, interval : Int in [0, 1, 2, 3, 4, 5, 6]) =
    expect transferred(study, interval) == printed(study, interval) within 1e-12

property "independent stores with translated amplitudes give the same curve" [numbers=float64] forall (study : Study, interval : Int in [0, 1, 2, 3, 4, 5, 6]) =
    expect independent(study, interval) == printed(study, interval) within 1e-12

property "transitions over successive intervals compose to the transition over their sum" [numbers=float64] forall (study : Study, interval : Int in [0, 1, 2, 3, 4, 5, 6]) =
    expect TransferCourse.scheduled(study, interval) == printed(study, interval) within 1e-12
    expect IndependentCourse.scheduled(study, interval) == printed(study, interval) within 1e-12

# The two stores as the linear equation dr1 = -a1 r1, dr2 = mu2 r1 - a2 r2,
# integrated by fourth-order Runge-Kutta in 300 steps over the first two
# retention intervals.
define flowed(study : Study, interval : Int) : Real[Fin 2] !{} =
    let p <- fitted(study)
    let a : Real[Fin 2, Fin 2] = [[-p.a1, 0.0], [p.mu2, -p.a2]]
    let f <- O.linear_field[2](a, [0.0, 0.0])
    let t <- elapsed(interval)
    let ts = for k : Fin 301. t * real(int(k)) / 300.0
    let path <- O.rk4[2, 301](f, [p.mu1, 0.0], ts)
    return path[300]

define stepped(study : Study, interval : Int) : Real[Fin 2] !{} =
    let p <- fitted(study)
    let initial <- F.Consolidation.initial(p)
    let t <- elapsed(interval)
    F.Consolidation.advance(p, initial, t)

property "the transition of the store chain is the flow of the two-store equation" [numbers=float64] forall (study : Study, interval : Int in [0, 1]) =
    expect flowed(study, interval) == stepped(study, interval) within 1e-10

test "the Dros curve at the seven intervals of Table 1" [numbers=float64] =
    expect printed_curve(Dros) == [0.47206109029132506, 0.37321777399978198, 0.29110968915721242, 0.27580398534221262, 0.25297493568256116, 0.17905453341128771, 0.020649485738070565] within 1e-12

test "the Ebbinghaus, Mack and Seitz curves at the seven intervals of Table 1" [numbers=float64] =
    expect printed_curve(Ebbinghaus) == [0.58185689619844212995, 0.44169964275019754603, 0.31834057984632389898, 0.31526598577702427744, 0.31042771794079282199, 0.29180584940067554048, 0.19823410520934871610] within 1e-12
    expect printed_curve(Mack) == [0.54476600874399024882, 0.43236871511686872938, 0.32308911898805097767, 0.32167666755371748765, 0.31946366507656228285, 0.31076285681062459673, 0.26150309082156960387] within 1e-12
    expect printed_curve(Seitz) == [0.44152423934178781063, 0.32433622971420748894, 0.26469011285949132055, 0.26295195363969757718, 0.26019478658866721010, 0.24945220400052123079, 0.19166466904635176381] within 1e-12

# The savings of Table 3 at the seven intervals.
define observed(study : Study) : Real[Fin 7] !{} =
    case study
        Ebbinghaus =>
            return [0.582, 0.442, 0.358, 0.337, 0.278, 0.254, 0.211]
        Mack =>
            return [0.544, 0.432, 0.285, 0.316, 0.365, 0.309, 0.258]
        Seitz =>
            return [0.442, 0.325, 0.270, 0.270, 0.286, 0.205, 0.201]
        Dros =>
            return [0.472, 0.373, 0.276, 0.317, 0.230, 0.168, 0.041]

define deviation(study : Study) : Real !{} =
    let fit <- printed_curve(study)
    let data <- observed(study)
    return sum((fit - data) * (fit - data))

# Table 5 prints, for each study, the summed squared deviation of the MCM
# fit from the savings of Table 3, and the amplitudes of the summed
# exponential fit, which the MCM parameters translate to. The printed
# deviation is within 5e-6 of the fitted one. For Ebbinghaus, the refitted
# optimum's deviation is 2.1e-6 below the deviation at the printed
# parameters, and the column is held to 1e-5. The printed deviations of the
# other three columns lie below the least-squares minimum for the savings as
# printed in Table 3 at these intervals, by about 1e-5 for Mack, 4.5e-5 for
# Seitz and 3.9e-5 for Dros, so no parameters reproduce them, and these
# columns are held to 1e-4.
test "the MCM rows of Table 5 against their printed squared deviations" [numbers=float64] =
    expect deviation(Ebbinghaus) == 0.00469 within 0.00001
    expect deviation(Mack) == 0.00356 within 0.0001
    expect deviation(Seitz) == 0.00276 within 0.0001
    expect deviation(Dros) == 0.00295 within 0.0001

define amplitudes(study : Study) : Real[Fin 2] !{} =
    let p <- fitted(study)
    F.Parallel.initial(p)

test "the MCM rows of Table 5 against its summed exponential rows" [numbers=float64] =
    expect amplitudes(Ebbinghaus) == [0.383, 0.321] within 0.0015
    expect amplitudes(Mack) == [0.315, 0.323] within 0.0015
    expect amplitudes(Seitz) == [0.304, 0.266] within 0.0015
    expect amplitudes(Dros) == [0.262, 0.3] within 0.0015

test "a lesion of store 1 after one hour separates transfer from independent decay" [numbers=float64] =
    expect TransferCourse.lesioned(Dros, 3600.0, 86400.0) == 0.1974203343710496 within 1e-12
    expect IndependentCourse.lesioned(Dros, 3600.0, 86400.0) == 0.27481287606206783 within 1e-12

define equal_rates() : F.Chain !{} =
    return {mu1 = 0.5, a1 = 0.001, mu2 = 0.0004, a2 = 0.001}

define equal_rate_gap(split : Bool) : Real !{} =
    let p <- equal_rates()
    let initial <- F.Consolidation.initial(p)
    let once <- F.Consolidation.advance(p, initial, 2400.0)
    let half <- F.Consolidation.advance(p, initial, 1200.0)
    let twice <- F.Consolidation.advance(p, half, 1200.0)
    return select(split, sum(twice), sum(once))

test "at equal rates the transfer coefficient still composes over intervals" [numbers=float64] =
    expect equal_rate_gap(true) == equal_rate_gap(false) within 1e-12
    expect equal_rate_gap(false) == 0.088903594223624253 within 1e-12
```

Murre and Dros replicate Ebbinghaus's savings experiment, recording an initial learning cost $L_1>0$ and a relearning cost $L_2$ to the same criterion of one correct serial recitation. The savings readout is $1-L_2/L_1$. A task in the sense of [`interaction`](../../../../packages/interaction/src/interaction.qvr.md) can retain the order of the practice, study, first relearning exposure, and test events and report this functional of each pair of stopping records. Costs can be counts or adjusted elapsed times, and the average of the ratios can differ from the ratio of the average costs. For instance, over the ten lists at the one-hour interval in Table 2, the mean of the ten per-list savings is about $.333$, while the savings of the mean costs is $1235/3684\simeq .335$. The text of the source says that Table 3 is based on time, while the values of that table reproduce from the mean repetition counts of Table 1. The text and the table thus disagree, and this page follows the table.

First-attempt recall in the replication follows a further exposure to the row, and so its relative insensitivity at some serial positions and the savings curve are measures of different records. An account of savings in terms of item-level retrieval would thus require a policy for rehearsal, output, repetition, and stopping, which the package does not supply ([Murre and Dros, 2015, pp. 3–7 and 12–15, Tables 1–3](https://doi.org/10.1371/journal.pone.0120644)).

The following block states the two savings readouts over the ten lists of Table 2 at the one-hour interval. The property checks that the savings of each list rounds to the Q column of that table. The test checks in exact arithmetic that the savings of the mean costs is $1235/3684$, which rounds to the Average row, and that the mean of the ten savings does not.

```qvr
record Session {learning : Real, relearning : Real}

signature SavingsReadout
    define savings[n : Nat](sessions : Session[Fin n]) : Real !{}

module RatioOfMeans : SavingsReadout
    export define savings[n : Nat](sessions : Session[Fin n]) : Real !{} =
        let first = map(sessions, s -> s.learning)
        let second = map(sessions, s -> s.relearning)
        return 1.0 - sum(second) / sum(first)

module MeanOfRatios : SavingsReadout
    export define savings[n : Nat](sessions : Session[Fin n]) : Real !{} =
        let ratios = map(sessions, s -> 1.0 - s.relearning / s.learning)
        return sum(ratios) / sum(map(sessions, s -> 1.0))

# Table 2, the ten lists at the one-hour interval, times in seconds.
define one_hour() : Session[Fin 10] !{} =
    return [{learning = 1690.0, relearning = 1280.0}, {learning = 1790.0, relearning = 1330.0}, {learning = 2070.0, relearning = 1235.0}, {learning = 1875.0, relearning = 1130.0}, {learning = 1775.0, relearning = 1245.0}, {learning = 1765.0, relearning = 1170.0}, {learning = 1680.0, relearning = 1125.0}, {learning = 1905.0, relearning = 1250.0}, {learning = 1805.0, relearning = 1155.0}, {learning = 2065.0, relearning = 1325.0}]

# The Q column of Table 2 at the one-hour interval.
define reported(list : Int) : Real !{} =
    let q = [0.243, 0.257, 0.403, 0.397, 0.299, 0.337, 0.330, 0.344, 0.360, 0.358]
    return q[list]

define list_savings(module M : SavingsReadout, list : Int) : Real !{} =
    let sessions <- one_hour()
    M.savings[1]([sessions[list]])

define average_savings(module M : SavingsReadout) : Real !{} =
    let sessions <- one_hour()
    M.savings[10](sessions)

property "each list's savings rounds to the Q column of Table 2" forall (list : Int in [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]) =
    let gap = list_savings(RatioOfMeans, list) - reported(list)
    expect gap >= -0.0005 && gap < 0.0005

test "the Average row of Table 2 is the savings of the mean costs, not the mean savings" =
    expect average_savings(RatioOfMeans) == 1235/3684 exactly
    let ratio_gap = average_savings(RatioOfMeans) - 0.335
    expect ratio_gap >= -0.0005 && ratio_gap < 0.0005
    let mean_gap = average_savings(MeanOfRatios) - 0.335
    expect mean_gap < -0.0005
```

## Brown et al. 2007

In the scale-independent memory, perception, and learning model (SIMPLE) of Brown et al., store the offset $\tau_i$ of each episode and any nontemporal coordinates. At a fixed probe time $T$, the temporal coordinate of episode $i$ is $m_i=\log(T-\tau_i)$, where the age $T-\tau_i$ is strictly positive. Let $D_{ij}$ be the absolute separation of two episodes on one dimension or their weighted city-block separation on several, and let $\mathcal C$ be the finite set of competing traces. The similarity $s_{ij}$ and the probability of response $j$ to probe $i$ are then

$$
s_{ij}=\exp(-cD_{ij}),\qquad
p(j\mid i,T)=\frac{s_{ij}^{\gamma}}{\sum_{k\in\mathcal C}s_{ik}^{\gamma}} .
$$

On the temporal dimension alone, $s_{ij}$ is the smaller age divided by the larger, raised to the power $c$. Use the same competition set $\mathcal C$ for both forms of the similarity, including any eligible traces from prior lists. The simulations of Brown et al. set $\gamma=1$. The response law can be computed in two ways with the response rules of [`memory_mechanisms.choice`](../../../../packages/memory_mechanisms/src/memory_mechanisms/choice.qvr.md), namely `Ratio.probabilities` applied to the powers $s_{ij}^{\gamma}$, or `Gumbel.probabilities` applied to the negated distances with scale $1/(c\gamma)$, which is a softmax on the distances with coefficient $-c\gamma$.

Forgetting arises in SIMPLE even when the traces do not change, since increasing $T$ may bring the log ages closer together. When all relevant ages are multiplied by the same positive constant, the time-only distances and the response law are invariant for fixed parameters, which follows from the ratio form of Eq. 4. A fixed response delay or a prior list whose ages are not rescaled can break that equality ([Brown et al., 2007, Eqs. 1–5 and Appendix](https://doi.org/10.1037/0033-295X.114.3.539)).

The following block states the confusion law in three forms, which are the ratio of ages of the appendix and the two response rules, for four items that end at 1, 2, 3 and 4 s.

```qvr
record Simple {c : Real, threshold : Real, slope : Real}

# Items end at 1, 2, 3 and 4 s; attempt r is made at first + spacing * r.
record Probe {first : Real, spacing : Real}

define ages(probe : Probe, attempt : Int) : Real[Fin 4] !{} =
    return for i : Fin 4. probe.first + probe.spacing * real(attempt) - real(int(i) + 1)

define free_recall() : Probe !{} =
    return {first = 8.0, spacing = 0.0}

define serial_recall() : Probe !{} =
    return {first = 5.0, spacing = 2.0}

signature Confusion
    define confusions(c : Real, ages : Real[Fin 4], attempt : Int) : Real[Fin 4] !{}

# The appendix form: the smaller age over the larger, raised to c.
module RatioRule : Confusion
    export define confusions(c : Real, ages : Real[Fin 4], attempt : Int) : Real[Fin 4] !{} =
        let target = ages[attempt]
        let eta = for j : Fin 4. exp(c * log(min(target, ages[j]) / max(target, ages[j])))
        return eta / sum(eta)

module PowerRule : Confusion
    export define confusions(c : Real, ages : Real[Fin 4], attempt : Int) : Real[Fin 4] !{} =
        let target = ages[attempt]
        let similarity = for j : Fin 4. exp(-c * abs(log(target) - log(ages[j])))
        C.Ratio.probabilities[4](unit, similarity)

module DistanceRule : Confusion
    export define confusions(c : Real, ages : Real[Fin 4], attempt : Int) : Real[Fin 4] !{} =
        let target = ages[attempt]
        let closeness = for j : Fin 4. -abs(log(target) - log(ages[j]))
        let scale : C.Scale = {spread = 1.0 / c}
        C.Gumbel.probabilities[4](scale, closeness)
```

For the recall summaries of Brown et al., apply `threshold_probability` from [`memory_mechanisms.choice`](../../../../packages/memory_mechanisms/src/memory_mechanisms/choice.qvr.md) to each conditional score, with threshold $t$ and scale $1/s$. The appendix then takes the diagonal for forward serial recall and, for free recall, the column sums capped at one. With the age arrays of Table A1 and $c=7$, $t=.6$, and $s=8$, the calculation in the last block of this page gives free recall proportions $(.730385,.587195,.635830,.846897)$ and serial recall proportions $(.901072,.616400,.441507,.514154)$, which round to the published summaries.

The capped column sum is the scoring rule that Brown et al. report. It generally differs from the probability of at least one success across independent probes. Where the source renormalizes a row, preserve that operation. The reconstruction simulations of Brown et al. also remove marginal response bias iteratively, and a matrix of adjusted marginals leaves the distribution on whole permutations unspecified. The generation of rehearsals, an endogenous order of queries, and latency remain open ([Brown et al., 2007, Eq. 6, pp. 545 and 558–559, and Table A1](https://doi.org/10.1037/0033-295X.114.3.539)).

```qvr
signature RecallSummary
    define free(p : Simple, item : Int) : Real !{}
    define serial(p : Simple, item : Int) : Real !{}

module Recall(M : Confusion) : RecallSummary
    define retrieval(p : Simple, probe : Probe, attempt : Int) : Real[Fin 4] !{} =
        let row <- ages(probe, attempt)
        let d <- M.confusions(p.c, row, attempt)
        traverse(d, x -> C.threshold_probability(x, p.threshold, 1.0 / p.slope))
    export define free(p : Simple, item : Int) : Real !{} =
        let probe <- free_recall()
        let rows <- traverse(for a : Fin 4. int(a), a -> retrieval(p, probe, a))
        return min(1.0, sum(for a : Fin 4. rows[a, item]))
    export define serial(p : Simple, item : Int) : Real !{} =
        let probe <- serial_recall()
        let row <- retrieval(p, probe, item)
        return row[item]

module Appendix = Recall(RatioRule)
module Powers = Recall(PowerRule)
module Distances = Recall(DistanceRule)

define illustration(threshold : Bool) : Simple !{} =
    return {c = 7.0, threshold = select(threshold, 0.6, 0.47), slope = 8.0}

define confusion_gap(module M : Confusion, serial : Bool, attempt : Int) : Real !{} =
    let probe <- select_probe(serial)
    let row <- ages(probe, attempt)
    let expected <- RatioRule.confusions(7.0, row, attempt)
    let actual <- M.confusions(7.0, row, attempt)
    return max(abs(actual - expected))

define select_probe(serial : Bool) : Probe !{} =
    if serial then
        serial_recall()
    else
        free_recall()

property "the package's choice rules give the appendix confusions" [numbers=float64] forall (serial : Bool, attempt : Int in [0, 1, 2, 3]) =
    expect confusion_gap(PowerRule, serial, attempt) == 0.0 within 1e-12
    expect confusion_gap(DistanceRule, serial, attempt) == 0.0 within 1e-12

define summary(module S : RecallSummary, serial : Bool, threshold : Bool, item : Int) : Real !{} =
    let p <- illustration(threshold)
    if serial then
        S.serial(p, item)
    else
        S.free(p, item)

property "the recall summaries agree across the three forms" [numbers=float64] forall (serial : Bool, threshold : Bool, item : Int in [0, 1, 2, 3]) =
    expect summary(Distances, serial, threshold, item) == summary(Appendix, serial, threshold, item) within 1e-12
    expect summary(Powers, serial, threshold, item) == summary(Appendix, serial, threshold, item) within 1e-12

test "free and serial recall summaries of Table A1" [numbers=float64] =
    expect summary(Distances, false, true, 0) == 0.73038502968841752 within 1e-12
    expect summary(Distances, false, true, 1) == 0.58719471163675128 within 1e-12
    expect summary(Distances, false, true, 2) == 0.63582993420706877 within 1e-12
    expect summary(Distances, false, true, 3) == 0.84689682268160396 within 1e-12
    expect summary(Distances, true, true, 0) == 0.90107244643216213 within 1e-12
    expect summary(Distances, true, true, 1) == 0.616399777808909 within 1e-12
    expect summary(Distances, true, true, 2) == 0.44150744934586932 within 1e-12
    expect summary(Distances, true, true, 3) == 0.51415383934144116 within 1e-12

test "the printed serial position curves are the rounded summaries" [numbers=float64] =
    expect summary(Distances, false, true, 0) == 0.73 within 0.005
    expect summary(Distances, false, true, 1) == 0.59 within 0.005
    expect summary(Distances, false, true, 2) == 0.64 within 0.005
    expect summary(Distances, false, true, 3) == 0.85 within 0.005
    expect summary(Distances, true, true, 0) == 0.90 within 0.005
    expect summary(Distances, true, true, 1) == 0.62 within 0.005
    expect summary(Distances, true, true, 2) == 0.44 within 0.005
    expect summary(Distances, true, true, 3) == 0.51 within 0.005

test "a lower threshold makes the cap bind for the first and last items" [numbers=float64] =
    expect summary(Distances, false, false, 0) == 1.0 within 1e-12
    expect summary(Distances, false, false, 1) == 0.98343824519069338 within 1e-12
    expect summary(Distances, false, false, 2) == 0.98203461510490026 within 1e-12
    expect summary(Distances, false, false, 3) == 1.0 within 1e-12
```

## References

- Brown, G. D. A., Neath, I., & Chater, N. (2007). A temporal ratio model of memory. *Psychological Review*, 114(3), 539–576. [doi:10.1037/0033-295X.114.3.539](https://doi.org/10.1037/0033-295X.114.3.539)
- Murre, J. M. J., & Dros, J. (2015). Replication and analysis of Ebbinghaus’ forgetting curve. *PLOS ONE*, 10(7), e0120644. [doi:10.1371/journal.pone.0120644](https://doi.org/10.1371/journal.pone.0120644)
