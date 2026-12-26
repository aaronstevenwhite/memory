---
title: "Response rules"
description: "Response rules: confidence ratings from ordered criteria and their law under normal evidence, the ratio and Gumbel rules for choosing among alternatives, and the logistic retrieval probability of ACT-R."
---

Retrieval yields evidence, such as the familiarity of a word, and a rule must turn that evidence into a response. The same evidence gives different response probabilities under different rules, so the rule is part of a model and has to be stated with it. This module gives rules for a single source of evidence and rules for choosing among several alternatives, and states each rule as the law of a response.

## Ratings from ordered criteria

`rating` compares a score $x$ with criteria $c_1 \leq \cdots \leq c_K$ and returns the number of criteria that the score reaches, an integer from 0 to $K$. With one criterion this is an old/new judgment and with several it is a confidence rating.

The criteria are a vector in increasing order. `rating` marks each criterion with $x \geq c_k$, takes the running conjunction of the marks with a scan from the first criterion, and sums the result. It thus counts the criteria before the first one that the score fails to reach: a score equal to a criterion reaches it, and a score with no criteria has rating 0. `rating` does not check the order. For criteria out of order it still counts only up to the first criterion not reached, which is the documented behavior and is tested below.

`rating` is the deterministic map from a score to a response. The law of the response is the declared family `Ordinal` of the next section, whose sampler applies `rating` to a draw of the evidence.

## The law of a rating

When the evidence is normal with mean $\mu$ and standard deviation $\sigma$, the rating $Y$ reaches criterion $c_r$ with probability $P(Y \geq r) = \Phi((\mu - c_r)/\sigma)$ for $r = 1, \ldots, K$, and $P(Y \geq 0) = 1$, so

$$P(Y = r) = P(Y \geq r) - P(Y \geq r + 1).$$

`Ordinal(location, spread, criteria)` declares this family over the ratings $0, \ldots, K$. Its `log_density` computes the difference of the two tail probabilities, and its `sample` draws the evidence and returns its `rating`. Since the two members are written separately, the host check `checks/test_declared_families.py` compares draws of the sampler with the mass, and sums the mass to one, at three settings of the location and spread. As the spread goes to zero, the law concentrates on the rating of $\mu$, which a property below checks at four scores with a spread of $10^{-6}$.

`Point(value)` declares the law of a rating that the evidence fixes, with all its mass at `value`. A program observes a rating from it when the values that the program has drawn determine the rating, as the REM and MINERVA 2 programs of [`memory_mechanisms.recognition`](recognition.qvr.md) do.

## Choosing among alternatives

A rule for choosing among $n$ alternatives maps their strengths, under parameters of its own, to a probability for each alternative. `ChoiceRule` is the signature of such rules, and the module gives two instances.

`Ratio.probabilities` makes the probabilities proportional to the strengths,

$$P(x) = \frac{a_x}{\sum_y a_y},$$

which is a distribution only for nonnegative strengths with a positive sum; it has no parameters. The function does not check this condition. On signed strengths it returns values that are not a distribution, and when the sum is zero the call stops with the runtime error `div_real divides by zero`.

`Gumbel.probabilities` assumes that each strength is perturbed by independent Gumbel noise of scale $s > 0$ and that the largest perturbed strength is chosen, which gives

$$P(x) = \frac{e^{a_x/s}}{\sum_y e^{a_y/s}}.$$

It subtracts the largest strength before taking exponentials, which leaves the probabilities unchanged and keeps the largest exponent at zero. The Gumbel rule is the ratio rule applied to the strengths $e^{a_x/s}$, and a property below checks that the two agree at the strengths and scales that it lists.

`Respond(R)` turns a rule `R` for $n$ alternatives into a decision model: its program `respond` draws the response from the rule's probabilities and observes it, and `probability` reads the probability of a response from the program's weight.

## Retrieval against a noisy threshold

`threshold_probability` gives the probability that an activation $A$ exceeds a threshold $\tau$ under logistic noise of scale $s > 0$. The logistic form is that of the retrieval-probability equation of ACT-R. [Anderson et al. (2004, p. 1042)](https://doi.org/10.1037/0033-295X.111.4.1036) say only that $s$ controls the noise, and the reading of $s$ as the scale of logistic noise is ours. The probability is

$$P(\text{retrieved}) = \frac{1}{1 + e^{-(A - \tau)/s}}.$$

Its arguments are the activation, the threshold, and the scale, in that order. The scale is not checked, and a call with a scale of zero stops with the runtime error `div_real divides by zero`. The equation is the Gumbel rule between two alternatives, retrieval with strength $A$ and failure with strength $\tau$, and a property below checks that the two agree.

The block below defines the rules.

```qvr
import std.weights as Weights

instance random : Random

export define rating[k : Nat](score : Real, criteria : Real[Fin k]) : Int !{} =
    let reached = map(criteria, cut -> select(score >= cut, 1, 0))
    let leading = scan(reached, 1, still -> hit -> still * hit)
    return fold(leading, 0, count -> hit -> count + hit)

#! The rating of evidence drawn from a normal law around `location`.
export distribution Ordinal[k : Nat](location : Real, spread : Real, criteria : Real[Fin k]) [spread=positive, support=nonnegative_integer] : Int
    define log_density(y : Int) : Real !{} =
        let above = exp(log_ndtr((location - criteria) / spread))
        let reaches = select(y == 0, 1.0, sum(for j : Fin k. select(int(j) == y - 1, above[j], 0.0)))
        let passes = sum(for j : Fin k. select(int(j) == y, above[j], 0.0))
        return log(reaches - passes)
    # checks/test_declared_families.py checks this sampler against the mass.
    define sample() : Int !{random} =
        let e <- perform random.sample[Real](site("evidence"), Normal(loc=0.0, scale=1.0))
        let r <- rating[k](location + spread * e, criteria)
        return r

#! The law of a rating that the evidence fixes: all its mass at `value`.
export distribution Point(value : Int) [support=nonnegative_integer] : Int
    define log_density(y : Int) : Real !{} =
        return log(select(y == value, 1.0, 0.0))

#! A rule that maps the strengths of n alternatives to the probability of
#! choosing each, under parameters of its own.
export signature ChoiceRule
    family Params : Type
    define probabilities[n : Nat](p : Params, strengths : Real[Fin n]) : Real[Fin n] !{}

#! Probabilities proportional to the strengths; the rule has no parameters.
export module Ratio : ChoiceRule
    export family Params : Type = Unit
    export define probabilities[n : Nat](p : Unit, strengths : Real[Fin n]) : Real[Fin n] !{} =
        return strengths / sum(strengths)

#! The scale of the Gumbel noise.
export record Scale {spread : Real}

#! The largest of the strengths perturbed by independent Gumbel noise of
#! scale `spread`.
export module Gumbel : ChoiceRule
    export family Params : Type = Scale
    export define probabilities[n : Nat](p : Scale, strengths : Real[Fin n]) : Real[Fin n] !{} =
        let weights = exp((strengths - max(strengths)) / p.spread)
        return weights / sum(weights)

object Trial : FinSet 1
object ResponsePosition : Int

#! A rule as a decision model: the response among n alternatives is drawn
#! from the rule's law.
export module Respond(R : ChoiceRule)
    export program respond[n : Nat](p : R.Params, strengths : Real[Fin n], response : Fin n) : Trial -> ResponsePosition
        let law <- R.probabilities(p, strengths)
        observe response <- Categorical(probs=law)
        let position = int(response)
        return position

    define weighed[n : Nat](p : R.Params, strengths : Real[Fin n], response : Int) : Int * LogWeight !{} =
        handle score with Weights.weigh[Int] in
            respond[n](p, strengths, from_int[Fin n](response))

    export define probability[n : Nat](p : R.Params, strengths : Real[Fin n], response : Int) : Real !{} =
        let run <- weighed[n](p, strengths, response)
        return exp(weight_value(run[1]))

export define threshold_probability(activation : Real, threshold : Real, scale : Real) : Real !{} =
    return sigmoid((activation - threshold) / scale)
```

## Examples

The tests check `rating` on the criteria $1/4$, $1/2$, and $3/4$: a score of $1/2$ reaches the first two, a score of 1 reaches all three, and a score of 0 reaches none. With the criteria given as $1/4$, $3/4$, and $1/2$, the rating of $1/2$ is 1, since counting stops at $3/4$. The last test checks that an activation equal to the threshold is retrieved with probability $1/2$, to within $10^{-15}$ in double precision.

```qvr
define confidence(score : Real) : Int !{} =
    rating[3](score, [0.25, 0.5, 0.75])

define no_criteria(score : Real) : Int !{} =
    let none : Real[Fin 0] = []
    rating[0](score, none)

define out_of_order(score : Real) : Int !{} =
    rating[3](score, [0.25, 0.75, 0.5])

test "a rating counts the criteria that the score reaches" =
    expect confidence(0.5) == 2 exactly
    expect confidence(1.0) == 3 exactly
    expect confidence(0.0) == 0 exactly
    expect no_criteria(0.5) == 0 exactly

test "counting stops at the first criterion that is not reached" =
    expect out_of_order(0.5) == 1 exactly

test "an activation at the threshold is retrieved with probability one half" [numbers=float64] =
    expect threshold_probability(1.0, 1.0, 0.5) == 0.5 within 1e-15
```

The law of a rating is checked against the standard normal distribution function: with evidence of mean $1/2$ and standard deviation 1 and criteria 0 and 1, the three ratings have probabilities $\Phi(-1/2)$, $\Phi(1/2) - \Phi(-1/2)$ and $\Phi(-1/2)$. With a spread of $10^{-6}$, every score away from the criteria receives its own rating with probability 1. The point law is checked, with no tolerance, to put mass one on its value and mass zero on the ratings beside it.

```qvr
program rated(location : Real, spread : Real, response : Int) : Trial -> ResponsePosition
    let criteria = [0.0, 1.0]
    observe response <- Ordinal(location=location, spread=spread, criteria=criteria)
    return response

define rated_weight(location : Real, spread : Real, response : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        rated(location, spread, response)

define rating_probability(location : Real, spread : Real, response : Int) : Real !{} =
    let run <- rated_weight(location, spread, response)
    return exp(weight_value(run[1]))

define sharp(score : Real) : Real !{} =
    let r <- rating[2](score, [0.0, 1.0])
    rating_probability(score, 0.000001, r)

program pointed(value : Int, response : Int) : Trial -> ResponsePosition
    observe response <- Point(value=value)
    return response

define pointed_weight(value : Int, response : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        pointed(value, response)

define point_mass(value : Int, response : Int) : Real !{} =
    let run <- pointed_weight(value, response)
    return exp(weight_value(run[1]))

test "the point law puts all its mass on its value" [numbers=float64] =
    expect point_mass(2, 2) == 1.0 within 0
    expect point_mass(2, 1) == 0.0 within 0
    expect point_mass(2, 3) == 0.0 within 0
    expect point_mass(0, 0) == 1.0 within 0

test "ratings of normal evidence follow the normal distribution function" [numbers=float64] =
    expect rating_probability(0.5, 1.0, 0) == 0.3085375387259869 within 1e-12
    expect rating_probability(0.5, 1.0, 1) == 0.38292492254802624 within 1e-12
    expect rating_probability(0.5, 1.0, 2) == 0.3085375387259869 within 1e-12

property "with vanishing spread the law of a rating concentrates on the rating" [numbers=float64] forall (x : Real in [-1, 1/4, 3/4, 2]) =
    expect sharp(x) == 1.0 within 1e-9
```

The choice rules are checked at scales of 1, 2, and $3/8$ against closed forms, and at strengths of 1000 and 1001, where the result $(1/(1+e), e/(1+e))$ is finite only because the largest strength is subtracted first. The ratio rule on $(3, -1)$ returns $(3/2, -1/2)$ exactly, which shows that it neither rejects negative strengths nor returns a distribution for them. The response programs of `Respond` are checked among three alternatives, where the Gumbel rule at scale $1/2$ on the strengths $(0, 1/2, 1)$ and the ratio rule on $(1, 2, 5)$ have closed forms, so that the programs are exercised beyond a choice between two.

The three properties check, at the strengths and scales that they list, the laws that relate the rules: (i) the Gumbel rule sums to one; (ii) it is the ratio rule on exponentiated strengths; and (iii) between retrieval and the threshold it is the logistic retrieval probability. They compare values in double precision to within $10^{-12}$, and so they support these laws at the listed points only.

```qvr
module RatioResponse = Respond(Ratio)
module GumbelResponse = Respond(Gumbel)

define gumbel_entry(strengths : Real[Fin 2], scale : Real, index : Int) : Real !{} =
    let p : Scale = {spread = scale}
    let probabilities <- Gumbel.probabilities[2](p, strengths)
    return probabilities[index]

define proportional_entry(strengths : Real[Fin 2], index : Int) : Real !{} =
    let probabilities <- Ratio.probabilities[2](unit, strengths)
    return probabilities[index]

define ratio_scores(scale : Real, index : Int) : Real !{} =
    gumbel_entry([1.0 - log(2.0), -log(4.0)], scale, index)

define gumbel_total(a : Real, b : Real, scale : Real) : Real !{} =
    let p : Scale = {spread = scale}
    let probabilities <- Gumbel.probabilities[2](p, [a, b])
    return sum(probabilities)

define gumbel_retrieval(activation : Real, threshold : Real, scale : Real) : Real !{} =
    let p : Scale = {spread = scale}
    GumbelResponse.probability[2](p, [activation, threshold], 0)

define ratio_of_exponentials(activation : Real, threshold : Real, scale : Real) : Real !{} =
    RatioResponse.probability[2](unit, [exp(activation / scale), exp(threshold / scale)], 0)

# Three alternatives, so that the response program is checked beyond a
# choice between two.
define gumbel_three(index : Int) : Real !{} =
    let p : Scale = {spread = 0.5}
    GumbelResponse.probability[3](p, [0.0, 0.5, 1.0], index)

define ratio_three(index : Int) : Real !{} =
    RatioResponse.probability[3](unit, [1.0, 2.0, 5.0], index)

test "the response programs draw among three alternatives" [numbers=float64] =
    expect gumbel_three(0) == 0.09003057317038046 within 1e-14
    expect gumbel_three(2) == 0.6652409557748219 within 1e-14
    expect ratio_three(1) == 0.25 within 1e-15

test "the Gumbel rule is the softmax of the strengths divided by the scale" [numbers=float64] =
    expect ratio_scores(1.0, 0) == 0.8446375965030364 within 1e-14
    expect ratio_scores(1.0, 1) == 0.15536240349696362 within 1e-14
    expect ratio_scores(2.0, 0) == 0.6998478812491185 within 1e-14
    expect ratio_scores(2.0, 1) == 0.3001521187508816 within 1e-14
    expect gumbel_entry([0.875, 0.5], 0.375, 0) == 0.7310585786300049 within 1e-14
    expect gumbel_entry([0.875, 0.5], 0.375, 1) == 0.2689414213699951 within 1e-14

test "the Gumbel rule subtracts the largest strength before taking exponentials" [numbers=float64] =
    expect gumbel_entry([1000.0, 1001.0], 1.0, 0) == 0.2689414213699951 within 1e-14
    expect gumbel_entry([1000.0, 1001.0], 1.0, 1) == 0.7310585786300049 within 1e-14

test "the ratio rule divides strengths of any sign by their sum" =
    expect proportional_entry([3.0, -1.0], 0) == 3/2 exactly
    expect proportional_entry([3.0, -1.0], 1) == -1/2 exactly

property "the Gumbel rule sums to one" [numbers=float64] forall (a : Real in [-2, 0, 3], b : Real in [-1, 1/2, 1000], s : Real in [1/4, 1, 2]) =
    expect gumbel_total(a, b, s) == 1.0 within 1e-12

property "the Gumbel rule is the ratio rule on exponentiated strengths" [numbers=float64] forall (a : Real in [-2, 0, 1/2, 3], t : Real in [0, 1], s : Real in [1/4, 1, 2]) =
    expect gumbel_retrieval(a, t, s) == ratio_of_exponentials(a, t, s) within 1e-12

property "the logistic retrieval probability is the Gumbel rule between retrieval and the threshold" [numbers=float64] forall (a : Real in [-2, 0, 1/2, 3], t : Real in [0, 1], s : Real in [1/4, 1, 2]) =
    expect gumbel_retrieval(a, t, s) == threshold_probability(a, t, s) within 1e-12
```

## References

- Anderson, J. R., Bothell, D., Byrne, M. D., Douglass, S., Lebiere, C., & Qin, Y. (2004). An integrated theory of the mind. *Psychological Review*, 111(4), 1036–1060. [doi:10.1037/0033-295X.111.4.1036](https://doi.org/10.1037/0033-295X.111.4.1036)
