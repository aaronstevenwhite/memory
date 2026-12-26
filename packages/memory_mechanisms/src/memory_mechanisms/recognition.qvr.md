---
title: "Recognition"
description: "The law of a confidence rating given the status of a probe and the criteria, with the dual-process model of Yonelinas (1994), REM.1 (Shiffrin and Steyvers, 1997) and the echo of MINERVA 2 (Hintzman, 1984) as instances, and ROC and zROC readouts written once for all of them."
---

In a recognition test with confidence ratings, a probe is either studied or not, and the participant rates it on a scale from "sure new" to "sure old". Models of recognition differ in the evidence that they compute for a probe, but each of them gives a law of the rating once the criteria that bound the categories are fixed. This module states a recognition model by that law, so that the receiver-operating characteristic (ROC) and its $z$-transform are computed once for every model.

## The confidence law

`Recognition` is the signature of a recognition model. Its family `Params` holds the parameters of a model and its design, `Status` holds the status of a probe, and `mass[k]` gives the probability that a probe of a given status receives a given rating, when $k$ nondecreasing criteria bound the $k + 1$ categories from 0 (sure new) to $k$ (sure old). A probe whose evidence exceeds the first $j$ criteria and no others receives the rating $j$.

The operations are generic in the number $k$ of criteria. A vector of the $k + 1$ masses has no type, since an extent cannot be written as one more than a static parameter, so the signature gives the mass of one category at a time. A program observes a rating from a declared law over `Int`. That law is `Ordinal` of [`memory_mechanisms.choice`](choice.qvr.md) for a rating of noisy evidence, and `Point` of the same module for a rating that a drawn configuration fixes.

Every instance must satisfy two laws. First, the probabilities of the $k + 1$ ratings sum to one for each status. Second, the cumulative rate $P(\text{rating} \geq j)$ at each boundary $j$ does not increase when every criterion is raised by the same amount. For a studied probe this rate is a hit rate, and for an unstudied one it is a false-alarm rate.

The masses of the instances involve the normal distribution function and the exponential, which have no exact value, so the laws cannot be an `equations` block. `Laws(R)` gives, for an instance `R`, the sum of the probabilities and the largest increase of a cumulative rate when the criteria are raised, and a property of each instance checks that the first is one and the second zero, to within rounding.

`Roc(R)` reads the ROC of a model from its law. Its `points` gives the false-alarm and hit rates at the $k$ boundaries for one setting of the criteria. Its `operating` gives the rates of an old/new judgment at one criterion, which is a rating with one criterion, read at the top category. Its `zline` gives the intercept and slope of the least-squares line through the probit transforms of the operating points at a list of criteria.

```qvr
import std.math as M
import std.weights as Weights
import memory_mechanisms.choice as C
import memory_mechanisms.traces as Trace

#! A recognition model: the law of the rating of a probe of a given status
#! when k nondecreasing criteria bound k + 1 categories.
export signature Recognition
    family Params : Type
    family Status : Type
    define mass[k : Nat](p : Params, status : Status, criteria : Real[Fin k], category : Int) : Real !{}

#! The two laws of a recognition model, stated for an instance.
export module Laws(R : Recognition)
    #! The sum of the probabilities of the k + 1 ratings.
    export define total[k : Nat](p : R.Params, status : R.Status, criteria : Real[Fin k]) : Real !{} =
        let bottom <- R.mass[k](p, status, criteria, 0)
        let rest <- traverse(for j : Fin k. int(j) + 1, c -> at(c))
        return bottom + sum(rest)
    where
        define at(category : Int) : Real !{} =
            R.mass[k](p, status, criteria, category)

    #! The probability of a rating at or above the boundary.
    export define rate[k : Nat](p : R.Params, status : R.Status, criteria : Real[Fin k], boundary : Int) : Real !{} =
        let bottom <- R.mass[k](p, status, criteria, 0)
        let rest <- traverse(for j : Fin k. int(j) + 1, c -> at(c))
        return select(boundary <= 0, bottom, 0.0) + sum(for j : Fin k. select(int(j) + 1 >= boundary, rest[j], 0.0))
    where
        define at(category : Int) : Real !{} =
            R.mass[k](p, status, criteria, category)

    #! The largest increase of a cumulative rate when every criterion is
    #! raised by `shift`, or zero if none increases.
    export define rise[k : Nat](p : R.Params, status : R.Status, criteria : Real[Fin k], shift : Real) : Real !{} =
        let before <- traverse(for j : Fin k. int(j) + 1, j -> unshifted(j))
        let after <- traverse(for j : Fin k. int(j) + 1, j -> shifted(j))
        return max(0.0, max(after - before))
    where
        define unshifted(boundary : Int) : Real !{} =
            rate[k](p, status, criteria, boundary)
        define shifted(boundary : Int) : Real !{} =
            rate[k](p, status, criteria + shift, boundary)

#! The receiver-operating characteristic of a recognition model.
export module Roc(R : Recognition)
    module Law = Laws(R)

    #! The false-alarm and hit rates at the k boundaries.
    export define points[k : Nat](p : R.Params, studied : R.Status, unstudied : R.Status, criteria : Real[Fin k]) : Real[Fin k, Fin 2] !{} =
        traverse(for j : Fin k. int(j) + 1, j -> point(j))
    where
        define point(boundary : Int) : Real[Fin 2] !{} =
            let alarm <- Law.rate[k](p, unstudied, criteria, boundary)
            let hit <- Law.rate[k](p, studied, criteria, boundary)
            return [alarm, hit]

    #! The false-alarm and hit rates of an old/new judgment at one criterion.
    export define operating(p : R.Params, studied : R.Status, unstudied : R.Status, criterion : Real) : Real[Fin 2] !{} =
        let alarm <- R.mass[1](p, unstudied, [criterion], 1)
        let hit <- R.mass[1](p, studied, [criterion], 1)
        return [alarm, hit]

    #! The intercept and slope of the least-squares line through the probit
    #! transforms of the operating points at the given criteria.
    export define zline[m : Nat](p : R.Params, studied : R.Status, unstudied : R.Status, criteria : Real[Fin m]) : Real[Fin 2] !{} =
        let rates <- traverse(criteria, x -> point(x))
        let x = for i : Fin m. ndtri(rates[i, 0])
        let y = for i : Fin m. ndtri(rates[i, 1])
        let count = sum(for i : Fin m. 1.0)
        let mx = sum(x) / count
        let my = sum(y) / count
        let slope = sum(for i : Fin m. (x[i] - mx) * (y[i] - my)) / sum(for i : Fin m. (x[i] - mx) * (x[i] - mx))
        return [my - slope * mx, slope]
    where
        define point(criterion : Real) : Real[Fin 2] !{} =
            operating(p, studied, unstudied, criterion)
```

## Recollection and familiarity

In the dual-process model of [Yonelinas (1994)](https://doi.org/10.1037/0278-7393.20.6.1341), a studied probe is recollected with probability $R$, and otherwise its rating is that of an equal-variance Gaussian familiarity with mean $d'$ against the criteria. An unstudied probe has $R = 0$ and familiarity with mean 0. The status of a probe pairs its item with the question. The item was studied in the list that the question names, studied in the other list, or not studied, and the question asks either which list the item was studied in or whether it is old. A recollected item is rated at the endpoint that its recovered source and the question license. An item recollected from the other list is thus rated sure new under a list question, which is our reading of Yonelinas (1994), and every other recollected item is rated sure old.

`DualProcess` is this model. Its program `confidence[k]` draws recollection, sums it out, and observes the rating from the ordinal law of unit-variance Gaussian evidence against the criteria. For an unrecollected item, the location of that law is the familiarity, and so the rating has the mass of its familiarity interval, that is, the difference of the Gaussian upper tails at its two boundaries. For a recollected item, the location is infinite in the direction of the routed endpoint. The ordinal law at that location is the point mass at the endpoint, and so a recollected rating has mass one there.

```qvr
object Trial : FinSet 1
object ResponsePosition : Int
object Recollected : FinSet 2

#! The status of an item relative to the question asked of it.
export family Item : Type
    constructor Named : Item
    constructor Other : Item
    constructor Lure : Item

#! The question of a test: which list an item was studied in, or whether it is old.
export family Question : Type
    constructor WhichList : Question
    constructor OldNew : Question

#! The endpoint of the scale at which a recollected item is rated.
export family Endpoint : Type deriving (Eq)
    constructor SureNew : Endpoint
    constructor SureOld : Endpoint

export record Strengths {recollection : Real, separation : Real}
export record Tested {item : Item, question : Question}

# Recollection drawn first, then the rating observed from the ordinal law of
# unit-variance Gaussian evidence against the criteria. An unrecollected item
# has its familiarity as the location. A recollected one has an infinite
# location in the direction of its endpoint: evidence above every criterion
# is rated k, and evidence below every criterion is rated 0, for any finite
# criteria, so the ordinal law at that location is the point mass at the
# routed endpoint.
program confidence[k : Nat](recalled : Real, mean : Real, criteria : Real[Fin k], top : Bool, category : Int) : Trial -> ResponsePosition
    let far <- M.inf()
    let edge = select(top, far, -far)
    let prior = [1.0 - recalled, recalled]
    marginalize z : Recollected <- Categorical(probs=prior)
        let location = select(z == 1, edge, mean)
        observe category <- C.Ordinal(location=location, spread=1.0, criteria=criteria)
    return category

define weighed[k : Nat](recalled : Real, mean : Real, criteria : Real[Fin k], top : Bool, category : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        confidence[k](recalled, mean, criteria, top, category)

#! The probability of recollection: R for a studied item and 0 for a lure.
export define recollection(p : Strengths, item : Item) : Real !{} =
    case item
        Lure =>
            return 0.0
        Named =>
            return p.recollection
        Other =>
            return p.recollection

#! The mean familiarity: d' for a studied item and 0 for a lure.
export define familiarity(p : Strengths, item : Item) : Real !{} =
    case item
        Lure =>
            return 0.0
        Named =>
            return p.separation
        Other =>
            return p.separation

#! The endpoint that a recollected source licenses: an item recollected
#! from the other list is excluded under a list question.
export define endpoint(item : Item, question : Question) : Endpoint !{} =
    case item
        Other =>
            case question
                WhichList =>
                    return SureNew
                OldNew =>
                    return SureOld
        Named =>
            return SureOld
        Lure =>
            return SureOld

#! The dual-process model of Yonelinas (1994).
export module DualProcess : Recognition
    export family Params : Type = Strengths
    export family Status : Type = Tested

    export define mass[k : Nat](p : Strengths, status : Tested, criteria : Real[Fin k], category : Int) : Real !{} =
        let recalled <- recollection(p, status.item)
        let mean <- familiarity(p, status.item)
        let end <- endpoint(status.item, status.question)
        let run <- weighed[k](recalled, mean, criteria, end == SureOld, category)
        return exp(weight_value(run[1]))
```

## Likelihood odds in REM.1

In REM.1 ([Shiffrin and Steyvers, 1997](https://doi.org/10.3758/BF03209391)), each studied word is stored as an image of $w$ feature values, positive integers with zero for an unfilled feature. Let $G(v) = g(1-g)^{v-1}$ be the base rate of the value $v > 0$. A coordinate of an image contributes a factor of one if it is unfilled, $1 - c$ for a mismatch with the probe, and $1 - c + c/G(v)$ for a match at $v$, and the product across coordinates is the likelihood ratio of the image, which is Eq. 4A of the source. The odds of a probe are the mean of the likelihood ratios of the $n$ images, and a probe is rated by the number of criteria that its odds exceed strictly, so that a single criterion at one gives the old/new response of REM.1.

`likelihood[w]` is the ratio of one image and `odds[w, n]` the odds of a probe against $n$ images. At study, each of the $t$ storage attempts at an empty coordinate succeeds with probability $u^*$, and a filled coordinate copies the studied value with probability $c$ and otherwise holds a value drawn from the base rate. Against a probe, a coordinate is thus unfilled, holds the probe's value, or holds another value, and only that class enters the ratio.

The program `stores` draws whether the coordinate is filled, whether it copies, and whether the drawn value is the probe's, and it observes the class that these three draws fix from the point law. `class_law` reads the law of one coordinate's class from that program, and `classes[w, n]` gives the law of every coordinate's class.

The classes of the $n w$ coordinates are independent, but the rating reads all of them at once. A program cannot yet sum a latent vector of a static length jointly, so `rem_rated` draws the configuration of classes as one latent over its $3^{n w}$ codes. The caller gives the number of codes as `s`, since an extent cannot be computed from $n$ and $w$, and `configurations` decodes code $x$ into the base-3 digits of $x$, with coordinate $(i, j)$ at place $i w + j$. The program reads the odds of the probe from the drawn configuration and observes the number of criteria that the odds exceed from the point law.

`rem_mass` gives the probability of a rating, and it refuses a wrong `s`. With a wrong `s` it reads the law of the codes at a position past its end, which stops the run with an error that a gather position is outside the axis.

```qvr
object Flag : FinSet 2

#! The parameters of REM.1: the base rate g of feature values, the
#! probability c that a stored value copies the studied one, the probability
#! u* that a storage attempt at an empty coordinate succeeds, and the number
#! t of attempts per feature.
export record RemParams {known_rate : Real, copying : Real, attempt_rate : Real, attempts : Int}

#! The status of a probe: the studied target or the distractor.
export family Probe : Type
    constructor Target : Probe
    constructor Distractor : Probe

#! The base rate g (1 - g)^(v - 1) of the value v.
export define base_rate(g : Real, value : Int) : Real !{} =
    return g * exp(real(value - 1) * log(1.0 - g))

#! The likelihood ratio of Eq. 4A of an image against a probe.
export define likelihood[w : Nat](p : RemParams, probe : Int[Fin w], image : Int[Fin w]) : Real !{} =
    let g = p.known_rate
    let c = p.copying
    let rates = for j : Fin w. g * exp(real(probe[j] - 1) * log(1.0 - g))
    return prod(for j : Fin w. select(image[j] == 0, 1.0, select(image[j] == probe[j], 1.0 - c + c / rates[j], 1.0 - c)))

#! The odds of a probe: the mean of the likelihood ratios of the images.
export define odds[w : Nat, n : Nat](p : RemParams, probe : Int[Fin w], images : Int[Fin n, Fin w]) : Real !{} =
    let ratios <- traverse(for i : Fin n. int(i), i -> ratio(i))
    return mean(ratios)
where
    define ratio(i : Int) : Real !{} =
        likelihood[w](p, probe, images[i])

#! The class of what one coordinate stores against a probe value: 0 if it
#! is unfilled, 1 if it holds the probe's value, and 2 if it holds another.
#! The t attempts all fail with probability (1 - u*)^t.
export program stores(p : RemParams, studied : Int, probe : Int, class : Int) : Trial -> ResponsePosition
    let unfilled = exp(real(p.attempts) * log(1.0 - p.attempt_rate))
    let fill = [unfilled, 1.0 - unfilled]
    let copy = [1.0 - p.copying, p.copying]
    let rate <- base_rate(p.known_rate, probe)
    let drawn = [1.0 - rate, rate]
    marginalize filled : Flag <- Categorical(probs=fill)
        marginalize copied : Flag <- Categorical(probs=copy)
            marginalize hit : Flag <- Categorical(probs=drawn)
                let matched = (copied == 1 && studied == probe) || (copied == 0 && hit == 1)
                let reached = select(filled == 0, 0, select(matched, 1, 2))
                observe class <- C.Point(value=reached)
    return class

define stored_weight(p : RemParams, studied : Int, probe : Int, class : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        stores(p, studied, probe, class)

#! The probability that a coordinate of a word with the studied value holds
#! each class against the probe value.
export define class_law(p : RemParams, studied : Int, probe : Int) : Real[Fin 3] !{} =
    traverse(for r : Fin 3. int(r), r -> at(r))
where
    define at(class : Int) : Real !{} =
        let run <- stored_weight(p, studied, probe, class)
        return exp(weight_value(run[1]))

#! The law of the class of every coordinate of every image against a probe.
export define classes[w : Nat, n : Nat](p : RemParams, words : Int[Fin n, Fin w], probe : Int[Fin w]) : Real[Fin n, Fin w, Fin 3] !{} =
    traverse(for i : Fin n. int(i), i -> image(i))
where
    define image(i : Int) : Real[Fin w, Fin 3] !{} =
        let word = words[i]
        traverse(for j : Fin w. int(j), j -> class_law(p, word[j], probe[j]))

#! The class of each coordinate in configuration x of n w coordinates, as
#! the base-3 digits of x, coordinate (i, j) at place i w + j.
export define configurations[s : Nat, n : Nat, w : Nat]() : Int[Fin s, Fin n, Fin w] !{} =
    let within = scan(for j : Fin w. 3, 1, acc -> b -> acc * b)
    let row = prod(for j : Fin w. 3)
    let across = scan(for i : Fin n. row, 1, acc -> b -> acc * b)
    return for x : Fin s, i : Fin n, j : Fin w. (int(x) / ((across[i] / row) * (within[j] / 3))) % 3

#! REM.1: the configuration of classes is drawn as one latent, the odds of
#! the probe are read from it, and the rating is the number of criteria
#! that the odds exceed strictly.
export program rem_rated[w : Nat, n : Nat, s : Nat, k : Nat](law : Real[Fin s], codes : Int[Fin s, Fin n, Fin w], matches : Real[Fin w], mismatch : Real, criteria : Real[Fin k], category : Int) : Trial -> ResponsePosition
    marginalize code : s <- Categorical(probs=law)
        let stored = codes[code]
        let ratios = for i : Fin n. prod(for j : Fin w. select(stored[i, j] == 0, 1.0, select(stored[i, j] == 1, matches[j], mismatch)))
        let odds = mean(ratios)
        let exceeded = sum(for j : Fin k. select(odds > criteria[j], 1, 0))
        observe category <- C.Point(value=exceeded)
    return category

define rem_weight[w : Nat, n : Nat, s : Nat, k : Nat](law : Real[Fin s], codes : Int[Fin s, Fin n, Fin w], matches : Real[Fin w], mismatch : Real, criteria : Real[Fin k], category : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        rem_rated[w, n, s, k](law, codes, matches, mismatch, criteria, category)

#! The probability that a probe receives a rating after the words are
#! studied, over the s = 3^(n w) configurations of classes.
export define rem_mass[w : Nat, n : Nat, s : Nat, k : Nat](p : RemParams, words : Int[Fin n, Fin w], probe : Int[Fin w], criteria : Real[Fin k], category : Int) : Real !{} =
    let law <- classes[w, n](p, words, probe)
    let codes <- configurations[s, n, w]()
    let joint = for x : Fin s. prod(for i : Fin n. prod(for j : Fin w. law[i, j, codes[x, i, j]]))
    let expected = prod(for i : Fin n. prod(for j : Fin w. 3))
    let count = sum(for x : Fin s. 1)
    let positions = for x : Fin s. select(count == expected, int(x), count)
    let complete = gather(joint, positions, axis=0)
    let c = p.copying
    let matches <- traverse(for j : Fin w. int(j), j -> matched(j))
    let run <- rem_weight[w, n, s, k](complete, codes, matches, 1.0 - c, criteria, category)
    return exp(weight_value(run[1]))
where
    define matched(j : Int) : Real !{} =
        let rate <- base_rate(p.known_rate, probe[j])
        return 1.0 - p.copying + p.copying / rate
```

## The echo of MINERVA 2

In [MINERVA 2](traces.qvr.md#minerva-2) ([Hintzman, 1984](https://doi.org/10.3758/BF03202365)), a probe is rated by the intensity of its echo against the criteria. Each of $e$ studied events of $n$ features is stored once, and each feature of each event is stored with probability $L$ independently, so that the $e n$ stored features form a mask. A probe receives the rating that `C.rating` gives its intensity, so that an intensity equal to a criterion counts as exceeding it.

As with REM, the rating reads every feature of the mask at once. `minerva_rated` draws the mask as one latent over its $2^{e n}$ codes, whose number the caller gives as `s`, and it observes the rating of the probe against the events stored under that mask from the point law. Mask $x$ keeps feature $j$ of event $i$ if the bit at place $i n + j$ of $x$ is one. `masks` decodes the codes, `mask_law` gives their law, and `intensity` gives the intensity of the echo under one mask. `minerva_mass` gives the probability of a rating, and it refuses a wrong `s` in the same way as `rem_mass`.

```qvr
#! The features kept by each of the s = 2^(e n) masks of e events of n
#! features: the bit at place i n + j of x keeps feature j of event i.
export define masks[s : Nat, e : Nat, n : Nat]() : Bool[Fin s, Fin e, Fin n] !{} =
    let within = scan(for j : Fin n. 2, 1, acc -> b -> acc * b)
    let row = prod(for j : Fin n. 2)
    let across = scan(for i : Fin e. row, 1, acc -> b -> acc * b)
    return for x : Fin s, i : Fin e, j : Fin n. (int(x) / ((across[i] / row) * (within[j] / 2))) % 2 == 1

#! The probability of each mask when each feature is stored with
#! probability `storage` independently.
export define mask_law[s : Nat, e : Nat, n : Nat](storage : Real) : Real[Fin s] !{} =
    let keeps <- masks[s, e, n]()
    return for x : Fin s. prod(for i : Fin e. prod(for j : Fin n. select(keeps[x, i, j], storage, 1.0 - storage)))

#! The intensity of the echo of a probe from the events stored under a mask.
export define intensity[e : Nat, n : Nat](events : Real[Fin e, Fin n], keep : Bool[Fin e, Fin n], probe : Real[Fin n]) : Real !{} =
    let traces = for i : Fin e, j : Fin n. select(keep[i, j], events[i, j], 0.0)
    let memory <- Trace.stored[e, n](traces)
    let echo <- Trace.Minerva.read[n, n](memory, probe)
    return echo.intensity

#! The encoding: the mask is drawn as one latent and summed out, and the
#! rating of the probe against the stored events is observed.
export program minerva_rated[e : Nat, n : Nat, s : Nat, k : Nat](law : Real[Fin s], keeps : Bool[Fin s, Fin e, Fin n], events : Real[Fin e, Fin n], probe : Real[Fin n], criteria : Real[Fin k], category : Int) : Trial -> ResponsePosition
    marginalize mask : s <- Categorical(probs=law)
        let keep = keeps[mask]
        let evidence <- intensity(events, keep, probe)
        let reached <- C.rating(evidence, criteria)
        observe category <- C.Point(value=reached)
    return category

define minerva_weight[e : Nat, n : Nat, s : Nat, k : Nat](law : Real[Fin s], keeps : Bool[Fin s, Fin e, Fin n], events : Real[Fin e, Fin n], probe : Real[Fin n], criteria : Real[Fin k], category : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        minerva_rated[e, n, s, k](law, keeps, events, probe, criteria, category)

#! The probability that a probe receives a rating after the events are
#! studied, over the s = 2^(e n) masks.
export define minerva_mass[e : Nat, n : Nat, s : Nat, k : Nat](storage : Real, events : Real[Fin e, Fin n], probe : Real[Fin n], criteria : Real[Fin k], category : Int) : Real !{} =
    let law <- mask_law[s, e, n](storage)
    let keeps <- masks[s, e, n]()
    let expected = prod(for i : Fin e. prod(for j : Fin n. 2))
    let count = sum(for x : Fin s. 1)
    let positions = for x : Fin s. select(count == expected, int(x), count)
    let complete = gather(law, positions, axis=0)
    let run <- minerva_weight[e, n, s, k](complete, keeps, events, probe, criteria, category)
    return exp(weight_value(run[1]))
```

## Examples

The first tests check the dual-process law against integration of the normal density, at $R = 0.3$, $d' = 1.1$ and the criteria $(-0.8, -0.2, 0.3, 0.8, 1.4)$. Two further tests check the law at two criteria against the normal distribution function, and that the ROC points at two criteria are the cumulative rates of the law. Another checks the $z$-transformed ROCs of Fig. 3 of Yonelinas (1994) against an independent least-squares fit at the false-alarm rates $0.1, \ldots, 0.9$. These comparisons are in double precision to within $10^{-12}$.

The properties check the two laws of the signature for the dual-process model. One test checks, with no tolerance, that a recollected item has mass one at its routed endpoint and mass zero at every other rating. The last test of the block applies `Laws` to `Leaky`, an instance that keeps nine tenths of an ordinal law and moves its location at twice the shift of the criteria. The laws report both faults, a total of $0.9$ and a positive rise.

```qvr
module DualLaws = Laws(DualProcess)
module DualRoc = Roc(DualProcess)

define strengths() : Strengths !{} =
    return {recollection = 0.3, separation = 1.1}

define cuts() : Real[Fin 5] !{} =
    return [-0.8, -0.2, 0.3, 0.8, 1.4]

define dual(item : Item, question : Question, category : Int) : Real !{} =
    let p <- strengths()
    let criteria <- cuts()
    DualProcess.mass[5](p, {item = item, question = question}, criteria, category)

define dual_two(item : Item, question : Question, category : Int) : Real !{} =
    let p <- strengths()
    DualProcess.mass[2](p, {item = item, question = question}, [-0.2, 0.8], category)

define dual_total(item : Item, question : Question, wide : Bool) : Real !{} =
    let p <- strengths()
    let criteria <- cuts()
    let five <- DualLaws.total[5](p, {item = item, question = question}, criteria)
    let two <- DualLaws.total[2](p, {item = item, question = question}, [-0.2, 0.8])
    return select(wide, five, two)

define dual_rise(item : Item, question : Question, shift : Real, wide : Bool) : Real !{} =
    let p <- strengths()
    let criteria <- cuts()
    let five <- DualLaws.rise[5](p, {item = item, question = question}, criteria, shift)
    let two <- DualLaws.rise[2](p, {item = item, question = question}, [-0.2, 0.8], shift)
    return select(wide, five, two)

define zroc(recollection : Real, separation : Real) : Real[Fin 2] !{} =
    let p : Strengths = {recollection = recollection, separation = separation}
    let criteria = for i : Fin 9. -ndtri(0.1 * real(int(i) + 1))
    DualRoc.zline[9](p, {item = Named, question = OldNew}, {item = Lure, question = OldNew}, criteria)

define dual_points(index : Int) : Real[Fin 2] !{} =
    let p <- strengths()
    let rates <- DualRoc.points[2](p, {item = Named, question = OldNew}, {item = Lure, question = OldNew}, [-0.2, 0.8])
    return rates[index]

test "the dual-process law against integration of the normal density" [numbers=float64] =
    expect dual(Named, WhichList, 0) == 0.020101591871201259581 within 1e-12
    expect dual(Named, WhichList, 5) == 0.56746200446773315389 within 1e-12
    expect dual(Other, WhichList, 0) == 0.32010159187120125958 within 1e-12
    expect dual(Other, WhichList, 3) == 0.11916322545935547398 within 1e-12
    expect dual(Lure, OldNew, 2) == 0.19717113162805566035 within 1e-12
    expect dual(Lure, OldNew, 5) == 0.080756659233771046496 within 1e-12

test "the dual-process law at two criteria against the normal distribution function" [numbers=float64] =
    expect dual_two(Named, OldNew, 0) == 0.067760339209927233206 within 1e-12
    expect dual_two(Named, OldNew, 1) == 0.19970166525780592068 within 1e-12
    expect dual_two(Named, OldNew, 2) == 0.73253799553226684611 within 1e-12
    expect dual_two(Other, WhichList, 0) == 0.36776033920992723321 within 1e-12
    expect dual_two(Lure, OldNew, 2) == 0.21185539858339668558 within 1e-12

test "the ROC points at two criteria are the cumulative rates of the law" [numbers=float64] =
    expect dual_points(0) == [0.57925970943910302304, 0.93223966079007271558] within 1e-12
    expect dual_points(1) == [0.21185539858339668558, 0.73253799553226680757] within 1e-12

test "the z-transformed ROCs of Fig. 3 against an independent fit" [numbers=float64] =
    expect zroc(0.33, 0.42) == [0.802213761751175216, 0.78428898142516403239] within 1e-12
    expect zroc(0.67, 0.42) == [1.2864847544851770082, 0.61345702561481368404] within 1e-12
    expect zroc(0.5, 0.94) == [1.4026680008829323254, 0.78910895886541885279] within 1e-12

property "the dual-process ratings sum to one" [numbers=float64] forall (item : Item, question : Question, wide : Bool) =
    expect dual_total(item, question, wide) == 1.0 within 1e-12

property "raising the dual-process criteria lowers every cumulative rate" [numbers=float64] forall (item : Item, question : Question, shift : Real in [0, 1/4, 1], wide : Bool) =
    expect dual_rise(item, question, shift, wide) == 0.0 within 1e-15

define certain(top : Bool, category : Int) : Real !{} =
    let run <- weighed[3](1.0, 1.0, [0.0, 1.0, 2.0], top, category)
    return exp(weight_value(run[1]))

# A recollected item is rated at its endpoint with probability one and at
# every other rating with probability zero, with no rounding.
test "a recollected item is rated at the routed endpoint exactly" [numbers=float64] =
    expect certain(true, 3) == 1.0 within 0
    expect certain(true, 0) == 0.0 within 0
    expect certain(true, 2) == 0.0 within 0
    expect certain(false, 0) == 1.0 within 0
    expect certain(false, 1) == 0.0 within 0
    expect certain(false, 3) == 0.0 within 0

# A model that breaks both laws: it keeps nine tenths of an ordinal law, and
# its location moves at twice the shift of the criteria, so that raising the
# criteria raises every cumulative rate. The laws must report both faults.
module Leaky : Recognition
    export family Params : Type = Unit
    export family Status : Type = Unit
    export define mass[k : Nat](p : Unit, status : Unit, criteria : Real[Fin k], category : Int) : Real !{} =
        let kept <- C.Ordinal.log_density(2.0 * sum(criteria), 1.0, criteria, category)
        return 0.9 * exp(kept)

module LeakyLaws = Laws(Leaky)

define leaky_total() : Real !{} =
    LeakyLaws.total[2](unit, unit, [-0.2, 0.8])

define leaky_rise(shift : Real) : Real !{} =
    LeakyLaws.rise[2](unit, unit, [-0.2, 0.8], shift)

# At the criteria (-0.2, 0.8) the location is 1.2, and a shift of 1/4 moves
# it to 2.2, so the rate of the boundary 2 rises from 0.9 Phi(0.4) to
# 0.9 Phi(1.15), the larger of the two increases.
test "the laws report a model whose ratings sum to 0.9 and whose rates rise" [numbers=float64] =
    expect leaky_total() == 0.9 within 1e-12
    expect leaky_rise(0.25) == 0.19755569047727301501 within 1e-12
    expect leaky_rise(0.0) == 0.0 within 0
```

The REM and MINERVA 2 tests check the laws at two sizes each against values that `checks/test_recognition_references.py` computes by enumerating the stored values and masks in exact rational arithmetic. Each size is an instance of `Recognition`, so the properties check the two laws of the signature for each. The host check also requires that a count `s` smaller than the number of codes is refused, for a REM study read over 27 configurations where it has 81 and for a MINERVA 2 study read over 8 masks where it has 16.

The REM tests use $g = 0.4$, $c = 0.7$, $u^* = 1/2$ and two attempts. The first study has two words over two features, $(6, 1)$ and $(3, 2)$, with the target $(6, 1)$ and the distractor $(2, 3)$. The second has one word over three features, $(2, 1, 3)$, with the target $(2, 1, 3)$ and the distractor $(2, 4, 1)$. Two tests precede the laws: one checks the ratio of an image and the odds of a probe, and the other checks the law of the class that a coordinate stores against a probe.

The MINERVA 2 tests store one event $(1, 1)$ at $L = 1/2$ and at $L = 3/10$, and two events $(1, 1)$ and $(1, -1)$ at $L = 3/10$. One test checks the encoding of `masks`, in which the bits of a code name the kept features. Another checks the ratings at the criteria $(1/8, 1)$, where every nonzero intensity of the target equals a criterion and thus counts as exceeding it.

```qvr
#! A REM study of two words over two features, with its two probes.
record RemPair {params : RemParams, words : Int[Fin 2, Fin 2], target : Int[Fin 2], distractor : Int[Fin 2]}

#! A REM study of one word over three features, with its two probes.
record RemSingle {params : RemParams, words : Int[Fin 1, Fin 3], target : Int[Fin 3], distractor : Int[Fin 3]}

module RemTwoWords : Recognition
    export family Params : Type = RemPair
    export family Status : Type = Probe
    export define mass[k : Nat](p : RemPair, status : Probe, criteria : Real[Fin k], category : Int) : Real !{} =
        case status
            Target =>
                rem_mass[2, 2, 81, k](p.params, p.words, p.target, criteria, category)
            Distractor =>
                rem_mass[2, 2, 81, k](p.params, p.words, p.distractor, criteria, category)

module RemThreeFeatures : Recognition
    export family Params : Type = RemSingle
    export family Status : Type = Probe
    export define mass[k : Nat](p : RemSingle, status : Probe, criteria : Real[Fin k], category : Int) : Real !{} =
        case status
            Target =>
                rem_mass[3, 1, 27, k](p.params, p.words, p.target, criteria, category)
            Distractor =>
                rem_mass[3, 1, 27, k](p.params, p.words, p.distractor, criteria, category)

module RemPairLaws = Laws(RemTwoWords)
module RemSingleLaws = Laws(RemThreeFeatures)

define rem_params() : RemParams !{} =
    return {known_rate = 0.4, copying = 0.7, attempt_rate = 0.5, attempts = 2}

define rem_pair() : RemPair !{} =
    let p <- rem_params()
    return {params = p, words = [[6, 1], [3, 2]], target = [6, 1], distractor = [2, 3]}

define rem_single() : RemSingle !{} =
    let p <- rem_params()
    return {params = p, words = [[2, 1, 3]], target = [2, 1, 3], distractor = [2, 4, 1]}

define rem_cuts() : Real[Fin 3] !{} =
    return [0.5, 1.0, 3.0]

define rem_two(status : Probe, category : Int) : Real !{} =
    let p <- rem_pair()
    let criteria <- rem_cuts()
    RemTwoWords.mass[3](p, status, criteria, category)

define rem_three(status : Probe, category : Int) : Real !{} =
    let p <- rem_single()
    let criteria <- rem_cuts()
    RemThreeFeatures.mass[3](p, status, criteria, category)

define rem_total(status : Probe, pair : Bool) : Real !{} =
    let a <- rem_pair()
    let b <- rem_single()
    let criteria <- rem_cuts()
    let two <- RemPairLaws.total[3](a, status, criteria)
    let three <- RemSingleLaws.total[3](b, status, criteria)
    return select(pair, two, three)

define rem_rise(status : Probe, shift : Real, pair : Bool) : Real !{} =
    let a <- rem_pair()
    let b <- rem_single()
    let criteria <- rem_cuts()
    let two <- RemPairLaws.rise[3](a, status, criteria, shift)
    let three <- RemSingleLaws.rise[3](b, status, criteria, shift)
    return select(pair, two, three)

# A study of two words over two features read over 27 configurations,
# not 81; `checks/test_recognition_references.py` requires that it is
# refused.
define wrong_configurations() : Real !{} =
    let p <- rem_pair()
    rem_mass[2, 2, 27, 3](p.params, p.words, p.target, [0.5, 1.0, 3.0], 0)

define rem_ratio(index : Int) : Real !{} =
    let p <- rem_params()
    let both <- odds[2, 2](p, [6, 1], [[6, 1], [3, 0]])
    let unfilled <- likelihood[3](p, [2, 1, 3], [0, 0, 0])
    let mixed <- likelihood[3](p, [2, 1, 3], [2, 5, 0])
    return select(index == 0, both, select(index == 1, unfilled, mixed))

define stored_class(studied : Int, probe : Int, class : Int) : Real !{} =
    let p <- rem_params()
    let law <- class_law(p, studied, probe)
    return law[class]

test "the ratio of an image and the odds of a probe" [numbers=float64] =
    expect rem_ratio(0) == 23.525272633744855 within 1e-12
    expect rem_ratio(1) == 1.0 within 0
    expect rem_ratio(2) == 0.965 within 1e-12

test "the class that a coordinate stores against a probe" [numbers=float64] =
    expect stored_class(6, 6, 0) == 0.25 within 1e-15
    expect stored_class(6, 6, 1) == 0.5319984 within 1e-12
    expect stored_class(6, 2, 1) == 0.054 within 1e-12
    expect stored_class(6, 2, 2) == 0.696 within 1e-12

test "the REM laws at two sizes against enumeration of the stored values" [numbers=float64] =
    expect rem_two(Target, 0) == 0.21962550959625832 within 1e-12
    expect rem_two(Target, 1) == 0.08535617100630169 within 1e-12
    expect rem_two(Target, 2) == 0.159744657 within 1e-12
    expect rem_two(Target, 3) == 0.53527366239744 within 1e-12
    expect rem_two(Distractor, 0) == 0.72735244022016 within 1e-12
    expect rem_two(Distractor, 1) == 0.22141856901952 within 1e-12
    expect rem_two(Distractor, 3) == 0.00596827185984 within 1e-12
    expect rem_three(Target, 0) == 0.104290758 within 1e-12
    expect rem_three(Target, 2) == 0.149660571 within 1e-12
    expect rem_three(Target, 3) == 0.627100071 within 1e-12
    expect rem_three(Distractor, 0) == 0.6504568584 within 1e-12
    expect rem_three(Distractor, 1) == 0.2393876584 within 1e-12
    expect rem_three(Distractor, 2) == 0.0477331416 within 1e-12

property "the REM ratings sum to one" [numbers=float64] forall (status : Probe, pair : Bool) =
    expect rem_total(status, pair) == 1.0 within 1e-12

property "raising the REM criteria lowers every cumulative rate" [numbers=float64] forall (status : Probe, shift : Real in [0, 1/4, 2], pair : Bool) =
    expect rem_rise(status, shift, pair) == 0.0 within 1e-15

#! A MINERVA 2 study of one event of two features, with a target and a lure.
record MinervaOne {storage : Real, events : Real[Fin 1, Fin 2], target : Real[Fin 2], lure : Real[Fin 2]}

#! A MINERVA 2 study of two events of two features.
record MinervaTwo {storage : Real, events : Real[Fin 2, Fin 2], target : Real[Fin 2], lure : Real[Fin 2]}

module MinervaOneEvent : Recognition
    export family Params : Type = MinervaOne
    export family Status : Type = Probe
    export define mass[k : Nat](p : MinervaOne, status : Probe, criteria : Real[Fin k], category : Int) : Real !{} =
        case status
            Target =>
                minerva_mass[1, 2, 4, k](p.storage, p.events, p.target, criteria, category)
            Distractor =>
                minerva_mass[1, 2, 4, k](p.storage, p.events, p.lure, criteria, category)

module MinervaTwoEvents : Recognition
    export family Params : Type = MinervaTwo
    export family Status : Type = Probe
    export define mass[k : Nat](p : MinervaTwo, status : Probe, criteria : Real[Fin k], category : Int) : Real !{} =
        case status
            Target =>
                minerva_mass[2, 2, 16, k](p.storage, p.events, p.target, criteria, category)
            Distractor =>
                minerva_mass[2, 2, 16, k](p.storage, p.events, p.lure, criteria, category)

module MinervaOneLaws = Laws(MinervaOneEvent)
module MinervaTwoLaws = Laws(MinervaTwoEvents)

define minerva_one(storage : Real) : MinervaOne !{} =
    return {storage = storage, events = [[1.0, 1.0]], target = [1.0, 1.0], lure = [1.0, -1.0]}

define minerva_two(storage : Real) : MinervaTwo !{} =
    return {storage = storage, events = [[1.0, 1.0], [1.0, -1.0]], target = [1.0, 1.0], lure = [-1.0, 1.0]}

define minerva_cuts() : Real[Fin 5] !{} =
    return [-0.1, 0.05, 0.1, 0.5, 0.9]

define minerva(storage : Real, status : Probe, category : Int) : Real !{} =
    let p <- minerva_one(storage)
    let criteria <- minerva_cuts()
    MinervaOneEvent.mass[5](p, status, criteria, category)

define minerva_pair(status : Probe, category : Int) : Real !{} =
    let p <- minerva_two(0.3)
    let criteria <- minerva_cuts()
    MinervaTwoEvents.mass[5](p, status, criteria, category)

# Two events of two features read over 8 masks, not 16;
# `checks/test_recognition_references.py` requires that it is refused.
define wrong_masks() : Real !{} =
    let p <- minerva_two(0.3)
    let criteria <- minerva_cuts()
    minerva_mass[2, 2, 8, 5](p.storage, p.events, p.target, criteria, 0)

define minerva_total(storage : Real, status : Probe, two : Bool) : Real !{} =
    let a <- minerva_one(storage)
    let b <- minerva_two(storage)
    let criteria <- minerva_cuts()
    let first <- MinervaOneLaws.total[5](a, status, criteria)
    let second <- MinervaTwoLaws.total[5](b, status, criteria)
    return select(two, second, first)

define minerva_rise(storage : Real, status : Probe, shift : Real, two : Bool) : Real !{} =
    let a <- minerva_one(storage)
    let b <- minerva_two(storage)
    let criteria <- minerva_cuts()
    let first <- MinervaOneLaws.rise[5](a, status, criteria, shift)
    let second <- MinervaTwoLaws.rise[5](b, status, criteria, shift)
    return select(two, second, first)

# The documented encoding of `masks`: code x keeps feature j of event i
# when the bit at place i n + j of x is one.
define kept(x : Int, i : Int, j : Int) : Bool !{} =
    let keeps <- masks[4, 1, 2]()
    return keeps[x, i, j]

test "the bits of a mask code name the kept features" =
    expect kept(1, 0, 0)
    expect not kept(1, 0, 1)
    expect kept(2, 0, 1)
    expect not kept(2, 0, 0)
    expect kept(3, 0, 0)
    expect kept(3, 0, 1)
    expect not kept(0, 0, 0)

define minerva_ties(status : Probe, category : Int) : Real !{} =
    let p <- minerva_one(0.5)
    MinervaOneEvent.mass[2](p, status, [0.125, 1.0], category)

# The target (1, 1) has intensity 1 when both features are stored, 1/8 when
# one is, and 0 when neither is; the lure (1, -1) has 0, 1/8, -1/8 and 0.
# At the criteria (1/8, 1) every nonzero intensity of the target equals a
# criterion, and an intensity equal to a criterion counts as exceeding it.
test "the MINERVA 2 ratings when the intensity equals a criterion" [numbers=float64] =
    expect minerva_ties(Target, 0) == 0.25 within 1e-15
    expect minerva_ties(Target, 1) == 0.5 within 1e-15
    expect minerva_ties(Target, 2) == 0.25 within 1e-15
    expect minerva_ties(Distractor, 0) == 0.75 within 1e-15
    expect minerva_ties(Distractor, 1) == 0.25 within 1e-15
    expect minerva_ties(Distractor, 2) == 0.0 within 0

test "the MINERVA 2 ratings of a target and a lure" [numbers=float64] =
    expect minerva(0.5, Target, 5) == 0.25 within 1e-15
    expect minerva(0.5, Target, 3) == 0.5 within 1e-15
    expect minerva(0.5, Target, 1) == 0.25 within 1e-15
    expect minerva(0.5, Distractor, 0) == 0.25 within 1e-15
    expect minerva(0.5, Distractor, 1) == 0.5 within 1e-15
    expect minerva(0.5, Distractor, 3) == 0.25 within 1e-15
    expect minerva(0.3, Target, 5) == 0.09 within 1e-15
    expect minerva(0.3, Target, 3) == 0.42 within 1e-15
    expect minerva(0.3, Distractor, 1) == 0.58 within 1e-15
    expect minerva(0.3, Distractor, 4) == 0.0 within 0

test "the MINERVA 2 ratings of two stored events against enumeration of the masks" [numbers=float64] =
    expect minerva_pair(Target, 0) == 0.1029 within 1e-15
    expect minerva_pair(Target, 3) == 0.4347 within 1e-15
    expect minerva_pair(Target, 4) == 0.0189 within 1e-15
    expect minerva_pair(Target, 5) == 0.0711 within 1e-15
    expect minerva_pair(Distractor, 0) == 0.5247 within 1e-15
    expect minerva_pair(Distractor, 1) == 0.3724 within 1e-15
    expect minerva_pair(Distractor, 3) == 0.1029 within 1e-15

property "the MINERVA 2 ratings sum to one" [numbers=float64] forall (storage : Real in [0, 3/10, 1/2, 1], status : Probe, two : Bool) =
    expect minerva_total(storage, status, two) == 1.0 within 1e-15

property "raising the MINERVA 2 criteria lowers every cumulative rate" [numbers=float64] forall (storage : Real in [3/10, 1/2], status : Probe, shift : Real in [0, 1/10, 1/2], two : Bool) =
    expect minerva_rise(storage, status, shift, two) == 0.0 within 1e-15
```

## References

- Hintzman, D. L. (1984). MINERVA 2: A simulation model of human memory. *Behavior Research Methods, Instruments, & Computers*, 16(2), 96–101. [doi:10.3758/BF03202365](https://doi.org/10.3758/BF03202365)
- Shiffrin, R. M., & Steyvers, M. (1997). A model for recognition memory: REM—retrieving effectively from memory. *Psychonomic Bulletin & Review*, 4(2), 145–166. [doi:10.3758/BF03209391](https://doi.org/10.3758/BF03209391)
- Yonelinas, A. P. (1994). Receiver-operating characteristics in recognition memory: Evidence for a dual-process model. *Journal of Experimental Psychology: Learning, Memory, and Cognition*, 20(6), 1341–1354. [doi:10.1037/0278-7393.20.6.1341](https://doi.org/10.1037/0278-7393.20.6.1341)
