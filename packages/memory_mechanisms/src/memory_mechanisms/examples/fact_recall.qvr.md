---
title: "Recall across sessions"
description: "Combine base-level activation with a noisy threshold to predict recall of a fact when time between sessions is rescaled."
---

This example computes the probability that a fact studied in one session is recalled at the start of the next. [van der Velde, Sense, Borst, and van Rijn (2026)](https://doi.org/10.1038/s41539-026-00447-1) find that no single forgetting curve describes recall both within a study session and across sessions separated by intervals from several seconds to multiple weeks. In one of the models they consider, the time between sessions is multiplied by a factor $h$ before it enters the forgetting function. This example computes the recall probability of that model from two components of the package. It reproduces the arithmetic of the model on chosen values and does not fit the model to the data of the source.

## Assumptions

Suppose that a fact was used at ages $t_{w,j}$, measured within the sessions, and that the sessions were $t_b$ apart. Its effective ages at the first test of the second session are $t_j = t_{w,j} + h\, t_b$, with $0 \leq h \leq 1$, the interval to which the source constrains $h$ so that the factor compresses clock time. `recall_probability` returns the probability for an $h$ in that interval, and it returns the problem `InvalidTimeScale(h)` for an $h$ outside the interval or one that is not a number. The probability of recall is

$$P = \frac{1}{1 + e^{-(A - \tau)/s}}, \qquad A = \log \sum_j t_j^{-d},$$

which combines [base-level activation](../forgetting.qvr.md#the-strength-of-a-history) with decay $d$ and a [noisy threshold](../choice.qvr.md#retrieval-against-a-noisy-threshold) $\tau$ with noise of scale $s$. The threshold is the Gumbel response rule between retrieval, with strength $A$, and failure, with strength $\tau$, so the example draws the response from `Respond(Gumbel)` and reads its probability from the program's weight.

## Calculation

The ages within the session are 1 and 3, $t_b = 6$, and $h = 1/2$, so the effective ages are 4 and 6. With $d = s = 1$ and $\tau = 0$, the sum is $1/4 + 1/6 = 5/12$ and the probability is $\frac{5/12}{1 + 5/12} = 5/17$.

The first test checks this value to within $10^{-14}$ in double precision. The second checks a limiting case, in which one use, an interval of $10^5$, and a decay of 100 give a probability that is zero to the same tolerance. The third checks the ends of the interval of $h$ with the same ages and $t_b$. At $h = 1$ the ages are the clock ages 7 and 9, and the probability is $16/79$. At $h = 0$ the ages are 1 and 3, and the probability is $4/7$. The test also checks that $h = 3/2$ and $h = -1/2$ each return the problem that carries the refused value. The host check `checks/test_fact_recall_references.py` recomputes the expected probabilities in exact rational arithmetic.

```qvr
import std.data as D
import std.math as M
import memory_mechanisms.choice as C
import memory_mechanisms.forgetting as F

module Recall = C.Respond(C.Gumbel)

#! Why a recall probability is refused. `InvalidTimeScale(h)`: the factor h
#! on the time between sessions lies outside [0, 1], or is not a number.
#! Eq. 5 of the source compresses clock time, and h in [0, 1] is its domain.
export family RecallProblem : Type
    constructor InvalidTimeScale : Real -> RecallProblem

#! The probability of recall at the first probe of the second session, with
#! effective ages t_j = t_wj + h t_b (Eq. 5), base-level activation (Eq. 1)
#! and the Gumbel threshold rule (Eq. 2), or the problem with h.
export define recall_probability[k : Nat](ages : Real[Fin k], between_sessions : Real, time_scale : Real, decay : Real, threshold : Real, noise : Real) : D.Result[RecallProblem, Real] !{} =
    if time_scale >= 0.0 && time_scale <= 1.0 then
        let activation <- F.base_level[k](ages + time_scale * between_sessions, decay)
        let scale : C.Scale = {spread = noise}
        let p <- Recall.probability[2](scale, [activation, threshold], 0)
        return D.Ok(p)
    else
        return D.Err(InvalidTimeScale(time_scale))

# The probability of a recall outcome, or not a number if it was refused,
# so that a test comparing it with a value fails.
define probability(result : D.Result[RecallProblem, Real]) : Real !{} =
    case result
        D.Ok(p) =>
            return p
        D.Err(_) =>
            M.nan()

# The h of a refused outcome, or not a number if it was not refused.
define refused_scale(result : D.Result[RecallProblem, Real]) : Real !{} =
    case result
        D.Err(InvalidTimeScale(h)) =>
            return h
        D.Ok(_) =>
            M.nan()

define two_sessions() : D.Result[RecallProblem, Real] !{} =
    recall_probability[2]([1.0, 3.0], 6.0, 0.5, 1.0, 0.0, 1.0)

define long_interval() : D.Result[RecallProblem, Real] !{} =
    recall_probability[1]([1.0], 100000.0, 1.0, 100.0, 0.0, 0.5)

test "between-session scaling applies to every earlier encounter" [numbers=float64] =
    expect probability(two_sessions()) == 0.29411764705882354 within 1e-14

test "a long interval and large exponent approach zero recall" [numbers=float64] =
    expect probability(long_interval()) == 0.0 within 1e-14

# At h = 1 the ages are the clock ages 7 and 9, and Eq. 5 is Eq. 1 of the
# source: the probability is (1/7 + 1/9) / (1 + 1/7 + 1/9) = 16/79.
define clock_time() : D.Result[RecallProblem, Real] !{} =
    recall_probability[2]([1.0, 3.0], 6.0, 1.0, 1.0, 0.0, 1.0)

# At h = 0 the break is compressed away, and the ages are 1 and 3:
# (1 + 1/3) / (1 + 1 + 1/3) = 4/7.
define no_break() : D.Result[RecallProblem, Real] !{} =
    recall_probability[2]([1.0, 3.0], 6.0, 0.0, 1.0, 0.0, 1.0)

# An h above one stretches clock time and an h below zero reverses it;
# neither is in the model.
define stretched() : D.Result[RecallProblem, Real] !{} =
    recall_probability[2]([1.0, 3.0], 6.0, 1.5, 1.0, 0.0, 1.0)

define reversed() : D.Result[RecallProblem, Real] !{} =
    recall_probability[2]([1.0, 3.0], 6.0, -0.5, 1.0, 0.0, 1.0)

test "h at the ends of [0, 1] gives a probability and h outside it the problem" [numbers=float64] =
    expect probability(clock_time()) == 0.20253164556962025 within 1e-14
    expect probability(no_break()) == 0.5714285714285714 within 1e-14
    expect refused_scale(stretched()) == 1.5 within 0
    expect refused_scale(reversed()) == -0.5 within 0
```

## Time-variant fact recall

For the first probe of a fact in the second session, the state is the history of earlier encounters with the probed item. In the scaled-age variant of [van der Velde et al. (2026)](https://doi.org/10.1038/s41539-026-00447-1), the effective ages are $t_j=t_{w,j}+h t_b$, where $t_b$ is the time between sessions, and the base level is $A=\log\sum_j t_j^{-d}$. The recall law is $\operatorname{Bernoulli}(\operatorname{logistic}((A-\tau)/s))$, which matches Equations 1, 2, and 5 of the source. The caller specifies which of $h$, $d$, and $\tau$ varies with the interval.

With known parameters, the translation preserves the conditional response law for each practice history and corresponding probe. It does not constrain the architecture's choice among competing chunks or its response times. The example above uses the exported activation and response rule with effective ages 4 and 6, and it checks the value $5/17$, which is the logistic transform of $\log(1/4+1/6)$.

The model comparison in the source suggests caution about identifying a mechanism. A change in the retrieval threshold and a change in the rate of memory loss can fit the same pattern of accuracy across sessions. Because activation and threshold are separate arguments that may each depend on time, the two accounts remain distinct in state and in the interventions they allow, even when a single binary response does not distinguish them.

## References

- van der Velde, M., Sense, F., Borst, J. P., & van Rijn, H. (2026). Explaining forgetting at different timescales requires a time-variant forgetting function. *npj Science of Learning*, 11, 64. [doi:10.1038/s41539-026-00447-1](https://doi.org/10.1038/s41539-026-00447-1)
