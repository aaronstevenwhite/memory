---
title: "Races of declared clocks"
description: "The probability that a clock wins a race of independent latency laws within an interval of time, and that no clock has finished by a deadline."
---

Several models of memory give a response and its latency as the outcome of a race. Instances of a stimulus race to be retrieved in the instance theory of automaticity, accumulators for the ongoing and the prospective responses race in models of prospective memory, and a search races against the end of the time allowed for recall. Each clock of such a race is a latency law, and the first clock to finish gives the response and its time. The [`chronometry`](https://github.com/quivers-dev/timeseries/blob/main/packages/chronometry/src/chronometry.qvr.md) package declares the signature `LatencyLaw` that every latency law implements, and `chronometry.races` scores the race of independent clocks at an exact time or at a deadline. This module uses both and adds what a model of memory compares with binned data: the probability that a given clock wins within an interval of time.

## Clocks and binned races

`clock` takes the parameters of any `LatencyLaw` and gives its law as a clock, or reports `InvalidParameters` when the law's own check rejects them. The clocks of a race may belong to different laws, an accumulator against an exponential clock for lapses of attention, for instance, so a race takes a list of clocks and not a vector of parameters.

If clock $i$ has density $f_i$ and survival function $S_i$, the probability that it wins within the interval $(l, u]$ is

$$P(i, l, u) = \int_l^u f_i(t) \prod_{j \neq i} S_j(t) \, dt,$$

whose integrand is the joint density that `chronometry.races` scores. `finishing` evaluates the integral by Gauss–Legendre quadrature with $m$ nodes, a static argument, and `unfinished` gives the probability $\prod_j S_j(d)$ that no clock has finished by $d$. Both report the problems of the race they score: `NoAlternatives` for a race without clocks and `InvalidObservation` for a winner outside the race. An interval that does not satisfy $0 \leq l < u$ is also an `InvalidObservation`.

For any interval with $l > 0$, the probabilities of winning summed over the clocks equal the drop in the probability that no clock has finished, $\prod_j S_j(l) - \prod_j S_j(u)$, and a property below checks this identity for a race of three different laws.

```qvr
import chronometry as T
import chronometry.laws as Laws
import chronometry.races as Race
import observation as O
import std.data as D

#! A clock with the law L at the parameters p, once L accepts them.
export define clock(module L : T.LatencyLaw, p : L.Params) : D.Result[O.Problem, Sampleable[Real]] !{} =
    let valid <- L.valid(p)
    if valid then
        let law <- L.law(p)
        return D.Ok(law)
    else
        return D.Err(O.InvalidParameters)

#! The probability that clock `winner` of the race finishes first within
#! (lower, upper], by Gauss-Legendre quadrature with m nodes.
export define finishing[m : Nat](
    laws : D.List[Sampleable[Real]], winner : Int, lower : Real, upper : Real,
) : D.Result[O.Problem, Real] !{} =
    if lower >= 0.0 && upper > lower then
        let rule = gauss_legendre(size=m)
        let half = 0.5 * (upper - lower)
        let nodes = half * rule.nodes + 0.5 * (lower + upper)
        let start : D.Result[O.Problem, Real] = D.Ok(0.0)
        fold(for i : Fin m. int(i), start, total -> i -> add(total, nodes[i], half * rule.weights[i]))
    else
        return D.Err(O.InvalidObservation)
where
    define add(total : D.Result[O.Problem, Real], t : Real, w : Real) : D.Result[O.Problem, Real] !{} =
        let term <- Race.score(laws, Race.Finish(winner, t))
        case (total, term)
            (D.Ok(sum), D.Ok(log_density)) =>
                return D.Ok(sum + w * exp(log_density))
            (D.Err(problem), _) =>
                return D.Err(problem)
            (_, D.Err(problem)) =>
                return D.Err(problem)

#! The probability that no clock of the race has finished by `deadline`.
export define unfinished(laws : D.List[Sampleable[Real]], deadline : Real) : D.Result[O.Problem, Real] !{} =
    let scored <- Race.score(laws, Race.Deadline(deadline))
    case scored
        D.Ok(log_survival) =>
            return D.Ok(exp(log_survival))
        D.Err(problem) =>
            return D.Err(problem)
```

## Examples

For exponential clocks with rates 2 and 3, the joint density of the first clock winning at $t$ is $2e^{-5t}$, so it wins within $(0.1, 0.4]$ with probability $\frac{2}{5}(e^{-0.5} - e^{-2})$, and the second with probability $\frac{3}{5}(e^{-0.5} - e^{-2})$; no clock has finished by $0.4$ with probability $e^{-2}$. The clocks are gamma laws of shape one from `chronometry.laws`, built through `clock`; the module imports `chronometry.laws` for these examples. The second test checks the problems that a race reports, and the property checks the identity above for a log-normal, a Wald and a Weibull clock over four intervals.

```qvr
define close(r : D.Result[O.Problem, Real], expected : Real, tolerance : Real) : Bool !{} =
    case r
        D.Ok(value) =>
            return abs(value - expected) <= tolerance
        D.Err(_) =>
            return false

define refused(r : D.Result[O.Problem, Real], expected : O.Problem) : Bool !{} =
    case r
        D.Ok(_) =>
            return false
        D.Err(problem) =>
            return problem == expected

define exponential_race() : D.Result[O.Problem, D.List[Sampleable[Real]]] !{} =
    let fast <- clock(Laws.GammaLaw, {shape = 1.0, rate = 3.0})
    let slow <- clock(Laws.GammaLaw, {shape = 1.0, rate = 2.0})
    case (slow, fast)
        (D.Ok(a), D.Ok(b)) =>
            return D.Ok(D.Cons(a, D.Cons(b, D.Nil)))
        (D.Err(problem), _) =>
            return D.Err(problem)
        (_, D.Err(problem)) =>
            return D.Err(problem)

define exponential_masses() : Bool !{} =
    let race <- exponential_race()
    case race
        D.Ok(laws) =>
            let first <- finishing[24](laws, 0, 0.1, 0.4)
            let second <- finishing[24](laws, 1, 0.1, 0.4)
            let left <- unfinished(laws, 0.4)
            let a <- close(first, 0.1884781505904083, 1e-13)
            let b <- close(second, 0.28271722588561243, 1e-13)
            let c <- close(left, 0.1353352832366127, 1e-15)
            return a && b && c
        D.Err(_) =>
            return false

define problems() : Bool !{} =
    let race <- exponential_race()
    let empty : D.List[Sampleable[Real]] = D.Nil
    let invalid <- clock(Laws.GammaLaw, {shape = 1.0, rate = -2.0})
    case (race, invalid)
        (D.Ok(laws), D.Err(O.InvalidParameters)) =>
            let none <- finishing[24](empty, 0, 0.1, 0.4)
            let outside <- finishing[24](laws, 2, 0.1, 0.4)
            let reversed <- finishing[24](laws, 0, 0.4, 0.1)
            let negative <- finishing[24](laws, 0, -0.1, 0.4)
            let a <- refused(none, O.NoAlternatives)
            let b <- refused(outside, O.InvalidObservation)
            let c <- refused(reversed, O.InvalidObservation)
            let d <- refused(negative, O.InvalidObservation)
            return a && b && c && d
        _ =>
            return false

test "an exponential race wins in proportion to the rates within an interval" [numbers=float64] =
    expect exponential_masses()

test "a race reports an empty race, a winner outside it, an interval out of order and parameters its law rejects" [numbers=float64] =
    expect problems()

define mixed_race() : D.Result[O.Problem, D.List[Sampleable[Real]]] !{} =
    let a <- clock(Laws.LogNormalLaw, {mu = -0.5, sigma = 0.4})
    let b <- clock(Laws.Wald, {drift = 2.0, threshold = 1.5})
    let c <- clock(Laws.WeibullLaw, {shape = 1.5, scale = 0.9})
    case (a, b, c)
        (D.Ok(x), D.Ok(y), D.Ok(z)) =>
            return D.Ok(D.Cons(x, D.Cons(y, D.Cons(z, D.Nil))))
        (D.Err(problem), _, _) =>
            return D.Err(problem)
        (_, D.Err(problem), _) =>
            return D.Err(problem)
        (_, _, D.Err(problem)) =>
            return D.Err(problem)

define winners_share_the_drop(lower : Real, upper : Real) : Bool !{} =
    let race <- mixed_race()
    case race
        D.Ok(laws) =>
            let first <- finishing[48](laws, 0, lower, upper)
            let second <- finishing[48](laws, 1, lower, upper)
            let third <- finishing[48](laws, 2, lower, upper)
            let before <- unfinished(laws, lower)
            let after <- unfinished(laws, upper)
            case (first, second, third, before, after)
                (D.Ok(a), D.Ok(b), D.Ok(c), D.Ok(s), D.Ok(t)) =>
                    return abs(a + b + c - (s - t)) <= 1e-10
                _ =>
                    return false
        D.Err(_) =>
            return false

property "the winners of an interval share the drop in the probability that no clock has finished" [numbers=float64] forall (lower : Real in [1/5, 1/2, 4/5, 11/10]) =
    expect winners_share_the_drop(lower, lower + 0.3)
```
