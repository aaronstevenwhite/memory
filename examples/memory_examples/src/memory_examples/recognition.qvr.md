---
title: "Recognition by recollection and by likelihood"
description: "Checked reductions of the dual-process model of Yonelinas (1994) and of REM.1 (Shiffrin and Steyvers, 1997)."
---

## Yonelinas 1994

In the dual-process model of recognition of [Yonelinas (1994)](https://doi.org/10.1037/0278-7393.20.6.1341), fix the status of a probe and the instruction under which it is tested. Let $R$ be the probability of recollection for a studied item, and let $U_j$ be the upper tail of its familiarity at the confidence boundary $j$. An unstudied item has the corresponding tail of the lure distribution and $R=0$.

The mass of recollection is assigned to the confidence endpoint that the recovered source and the instruction license. Thus the cumulative probability of acceptance at an interior boundary is $R+(1-R)U_j$ under inclusion or ordinary old/new recognition and $(1-R)U_j$ under exclusion. Each familiarity interval receives its difference of Gaussian distribution functions, to which the mass of recollection is added if it is routed to the same category. This gives the same finite vector of confidence probabilities as thresholding the continuous familiarity independently of recollection.

The normal integrals are inputs to this readout and are not computed by the package. `threshold_probability` has logistic noise, and at a fixed scale its tails generically differ from the Gaussian ones.

With matched criteria and process probabilities across paired inclusion and exclusion conditions, the difference between their acceptance probabilities recovers $R$ at the corresponding boundary. Yonelinas reports departures from the model at some extremes, which qualify the empirical adequacy of this endpoint policy ([Yonelinas, 1994, pp. 1343–1345 and 1351–1353](https://doi.org/10.1037/0278-7393.20.6.1341)).

```qvr
import std.data as D
import memory_mechanisms.association as A
import memory_mechanisms.choice as C
import memory_mechanisms.recognition as Rec
import std.weights as Weights

module DualRoc = Rec.Roc(Rec.DualProcess)

define fixture() : Rec.Strengths !{} =
    return {recollection = 0.3, separation = 1.1}

# Five familiarity criteria bound six confidence categories, from 0 (sure
# new) to 5 (sure old).
define criteria() : Real[Fin 5] !{} =
    return [-0.8, -0.2, 0.3, 0.8, 1.4]

# The probability that equal-variance Gaussian familiarity with the given
# mean exceeds each of the k criteria.
define upper_tails[k : Nat](mean : Real, cuts : Real[Fin k]) : Real[Fin k] !{} =
    return for j : Fin k. ndtr(mean - cuts[j])

# The cumulative acceptance of the audit, R + (1 - R) U_j when recollection
# is routed to the top and (1 - R) U_j when it is routed to the bottom.
define acceptance[k : Nat](p : Rec.Strengths, cuts : Real[Fin k], item : Rec.Item, question : Rec.Question, boundary : Int) : Real !{} =
    let recalled <- Rec.recollection(p, item)
    let mean <- Rec.familiarity(p, item)
    let end <- Rec.endpoint(item, question)
    let tails <- upper_tails[k](mean, cuts)
    let top = end == Rec.SureOld
    let routed = select(top, recalled, 0.0)
    let count = sum(for j : Fin k. 1)
    let tail = sum(for j : Fin k. select(int(j) + 1 == boundary, tails[j], 0.0))
    if boundary == 0 then
        return 1.0
    else
        if boundary == count + 1 then
            return 0.0
        else
            return routed + (1.0 - recalled) * tail

# The confidence law as differences of cumulative acceptance between
# neighbouring boundaries.
module Cumulative : Rec.Recognition
    export family Params : Type = Rec.Strengths
    export family Status : Type = Rec.Tested
    export define mass[k : Nat](p : Rec.Strengths, status : Rec.Tested, cuts : Real[Fin k], category : Int) : Real !{} =
        let low <- acceptance[k](p, cuts, status.item, status.question, category)
        let high <- acceptance[k](p, cuts, status.item, status.question, category + 1)
        return low - high

define drawn_mass(item : Rec.Item, question : Rec.Question, category : Int) : Real !{} =
    let p <- fixture()
    let cuts <- criteria()
    Rec.DualProcess.mass[5](p, {item = item, question = question}, cuts, category)

define cumulative_mass(item : Rec.Item, question : Rec.Question, category : Int) : Real !{} =
    let p <- fixture()
    let cuts <- criteria()
    Cumulative.mass[5](p, {item = item, question = question}, cuts, category)

property "drawing recollection and familiarity gives the audit's confidence law" [numbers=float64] forall (item : Rec.Item, question : Rec.Question, category : Int in [0, 1, 2, 3, 4, 5]) =
    expect drawn_mass(item, question, category) == cumulative_mass(item, question, category) within 1e-12

# Acceptance at a boundary under inclusion minus acceptance under exclusion.
define recovered(boundary : Int) : Real !{} =
    let masses <- traverse(for k : Fin 6. int(k), k -> inclusion_minus_exclusion(k))
    return sum(for k : Fin 6. select(int(k) >= boundary, masses[k], 0.0))

define inclusion_minus_exclusion(category : Int) : Real !{} =
    let included <- drawn_mass(Rec.Named, Rec.WhichList, category)
    let excluded <- drawn_mass(Rec.Other, Rec.WhichList, category)
    return included - excluded

property "inclusion minus exclusion recovers recollection at every interior boundary" [numbers=float64] forall (boundary : Int in [1, 2, 3, 4, 5]) =
    expect recovered(boundary) == 0.3 within 1e-12

# The z-transformed ROC of Fig. 3: the line through the old/new operating
# points of the model at the criteria that give false-alarm rates .1 to .9.
define zroc(recollection : Real, separation : Real) : Real[Fin 2] !{} =
    let p : Rec.Strengths = {recollection = recollection, separation = separation}
    let cuts = for i : Fin 9. -ndtri(0.1 * real(int(i) + 1))
    DualRoc.zline[9](p, {item = Rec.Named, question = Rec.OldNew}, {item = Rec.Lure, question = Rec.OldNew}, cuts)

define intercept(recollection : Real, separation : Real) : Real !{} =
    let line <- zroc(recollection, separation)
    return line[0]

# The values that Yonelinas (1994, p. 1343) gives in the body text for
# Fig. 3: intercepts .80, 1.28 and 1.39,
# and slopes .79 and about .79 for the curves at (.33, .42) and (.5, .94).
# The fit reproduces each within .015. The printed slope .58 at (.67, .42)
# is not reproduced: the fit gives .613.
test "the z-transformed ROCs of Fig. 3 against the printed values" [numbers=float64] =
    expect zroc(0.33, 0.42) == [0.80, 0.79] within 0.015
    expect intercept(0.67, 0.42) == 1.28 within 0.015
    expect zroc(0.5, 0.94) == [1.39, 0.79] within 0.015
```

## Shiffrin and Steyvers 1997

Retrieving Effectively from Memory (REM; [Shiffrin and Steyvers, 1997](https://doi.org/10.3758/BF03209391)) also uses an explicit list of occurrences, with positive integers for feature values and zero for an unfilled feature. Its match differs from the cubic echo of MINERVA 2. Let $G(v)=g(1-g)^{v-1}$ be the base rate that the system assigns to the value $v>0$. A coordinate of a trace contributes a factor of one if it is unfilled, $1-c$ for an observed mismatch, and $1-c+c/G(v)$ for a match at $v$, and the product across coordinates is the likelihood ratio $\lambda_i$ of image $i$.

The odds are the mean of the likelihood ratios, which `pool` computes with unit contents before division by the number of images. Under REM.1, these odds assume unit prior odds and, under the hypothesis that the probe is old, one image of the same item that is equally likely to be any of the images. The response applies the same strict threshold at one, or the ordered confidence criteria with the same convention at a boundary.

The vectors and parameters printed in Fig. 1 give odds of $11027/12000$ for the distractor and $96883/18000$ for the target, and thus a correct rejection and a hit respectively ([Shiffrin and Steyvers, 1997, Eqs. 1–4, Fig. 1, and Appendix A](https://doi.org/10.3758/BF03209391)).

```qvr
# The parameters of Fig. 1, with u* = .5 and two storage attempts per
# feature.
define design() : Rec.RemParams !{} =
    return {known_rate = 0.4, copying = 0.7, attempt_rate = 0.5, attempts = 2}

define likelihood(probe : Int[Fin 4], image : Int[Fin 4]) : Real !{} =
    let p <- design()
    Rec.likelihood[4](p, probe, image)

# The odds pool the likelihood ratios of the images: a trace memory whose
# match is the ratio and whose content is their sum.
module Images : A.TraceMemory
    export family Trace : Type = Int[Fin 4]
    export family Cue : Type = Int[Fin 4]
    export family Content : Type = Real
    export define zero() : Real !{} =
        return 0.0
    export define match(probe : Int[Fin 4], image : Int[Fin 4]) : Real !{} =
        likelihood(probe, image)
    export define accumulate(total : Real, ratio : Real, image : Int[Fin 4]) : Real !{} =
        return total + ratio

module PooledImages = A.Pooled(Images)

define odds(probe : Int[Fin 4], images : D.List[Int[Fin 4]]) : Real !{} =
    let total <- PooledImages.read(probe, images)
    let n <- D.length(images)
    return total / real(n)

define figure_odds(target : Bool) : Real !{} =
    let empty : D.List[Int[Fin 4]] = D.Nil
    let images = D.Cons([0, 1, 0, 3], D.Cons([2, 2, 1, 0], empty))
    if target then
        odds([6, 1, 1, 3], images)
    else
        odds([2, 3, 4, 3], images)

# The odds of the core computation over the same two images.
define core_odds(target : Bool) : Real !{} =
    let p <- design()
    let images = [[0, 1, 0, 3], [2, 2, 1, 0]]
    if target then
        Rec.odds[4, 2](p, [6, 1, 1, 3], images)
    else
        Rec.odds[4, 2](p, [2, 3, 4, 3], images)

test "Fig. 1 odds" [numbers=float64] =
    expect figure_odds(false) == 0.91891666666666667 within 1e-12
    expect figure_odds(true) == 5.3823888888888889 within 1e-12
    expect core_odds(false) == 0.91891666666666667 within 1e-12
    expect core_odds(true) == 5.3823888888888889 within 1e-12
```

For a fixed finite set of studied feature vectors and test probes, the encoding law of REM.1 also has an exact finite quotient. At each coordinate, the quotient keeps zero and the feature values that can ever be compared, and it pools the remaining positive values into one symbol. An encoding attempt at an empty coordinate succeeds with probability $u^*$, in which case it copies the input with probability $c$ and otherwise draws from a geometric base rate. The pooled symbol receives the sum of the probabilities of all the values collapsed into it, and a filled coordinate retains its value.

Any collapsed value at a queried coordinate always gives the same mismatch factor and receives the same later storage updates. These conditions give equality of both the transition law and the observation law, including the dependence across test probes that a shared store induces. The quotient holds for comparisons known in advance. An arbitrarily generated probe may itself have a value in the pooled tail, whose identity and base rate would then matter ([Shiffrin and Steyvers, 1997, Storage, Retrieval, and Appendix A](https://doi.org/10.3758/BF03209391)).

The code checks the quotient on the first two features of the two words of Fig. 1, with two storage attempts per feature, not on the four features of the figure, whose enumeration runs for about an hour. Two features still exercise the dependence that the shared store induces between the two test probes. A second distractor, which shares its first value with the target, exercises the case in which two probes share a value at a coordinate. A further test checks the law of one coordinate whose studied value is the value of both probes. A stored copy is then counted in the distractor's class, and the target's class has no mass. The expected values are our own enumeration of every stored image, not values from the source.

The same study is also stated as an instance of the `Recognition` signature of [`memory_mechanisms.recognition`](../../../../packages/memory_mechanisms/src/memory_mechanisms/recognition.qvr.md), which rates a probe by the number of criteria that its odds exceed. One test checks the law of the rating at five criteria against exact rational arithmetic. Another checks that the rate of the target above a criterion of one is the hit rate of the joint law of the records, that is, the sum of the two records that accept the target.

```qvr
object Trial : FinSet 1
object Stored : FinSet 4

object Flag : FinSet 2
object Drawn : FinSet 3

# What a coordinate of a word with the studied value stores against the two
# probes, as `Rec.stores` draws it against one: whether the coordinate is
# filled, whether it copies the studied value, and otherwise which value the
# base rate draws, the distractor's, the target's or another. The class is
# observed: unfilled (0), the distractor's value (1), the target's value
# (2), or another value (3). A target value equal to the distractor's has
# no class of its own and is counted as the distractor's.
program two_probe_stores(p : Rec.RemParams, studied : Int, d : Int, t : Int, class : Int) : Trial -> Trial
    let unfilled = exp(real(p.attempts) * log(1.0 - p.attempt_rate))
    let fill = [unfilled, 1.0 - unfilled]
    let copy = [1.0 - p.copying, p.copying]
    let rate_d <- Rec.base_rate(p.known_rate, d)
    let rate_t <- Rec.base_rate(p.known_rate, t)
    let own_t = select(t == d, 0.0, rate_t)
    let values = [rate_d, own_t, 1.0 - rate_d - own_t]
    let copied_class = select(studied == d, 1, select(studied == t, 2, 3))
    marginalize filled : Flag <- Categorical(probs=fill)
        marginalize copied : Flag <- Categorical(probs=copy)
            marginalize value : Drawn <- Categorical(probs=values)
                let reached = select(filled == 0, 0, select(copied == 1, copied_class, value + 1))
                observe class <- C.Point(value=reached)
    return class

define two_probe_weight(p : Rec.RemParams, studied : Int, d : Int, t : Int, class : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        two_probe_stores(p, studied, d, t, class)

# The law of the four classes, read from the program.
define two_probe_law(p : Rec.RemParams, studied : Int, d : Int, t : Int) : Real[Fin 4] !{} =
    traverse(for r : Fin 4. int(r), r -> at(r))
where
    define at(class : Int) : Real !{} =
        let run <- two_probe_weight(p, studied, d, t, class)
        return exp(weight_value(run[1]))

# The ratio that each class contributes against a probe at one coordinate.
define class_ratios(p : Rec.RemParams, shown : Int, d : Int, t : Int) : Real[Fin 4] !{} =
    let rate <- Rec.base_rate(p.known_rate, shown)
    let c = p.copying
    let matched = 1.0 - c + c / rate
    return [1.0, select(d == shown, matched, 1.0 - c), select(t == shown, matched, 1.0 - c), 1.0 - c]

# Study and test: the stored class of each feature of each image is drawn
# from its law, the odds of both probes are read from the four classes, and
# the record of both responses is observed at once, so that the four
# records receive the joint law that the shared store induces. A record is
# numbered 2 r + a for the rejection r of the distractor and the acceptance
# a of the target.
program study_and_test(first : Real[Fin 2, Fin 4], second : Real[Fin 2, Fin 4], against_d : Real[Fin 2, Fin 4], against_t : Real[Fin 2, Fin 4], record : Int) : Trial -> Trial
    let first0 = first[0]
    let first1 = first[1]
    let second0 = second[0]
    let second1 = second[1]
    marginalize a : Stored <- Categorical(probs=first0)
        marginalize b : Stored <- Categorical(probs=first1)
            marginalize c : Stored <- Categorical(probs=second0)
                marginalize e : Stored <- Categorical(probs=second1)
                    let odds_d = 0.5 * (against_d[0, a] * against_d[1, b] + against_d[0, c] * against_d[1, e])
                    let odds_t = 0.5 * (against_t[0, a] * against_t[1, b] + against_t[0, c] * against_t[1, e])
                    let rejects = select(odds_d < 1.0, 1, 0)
                    let accepts = select(odds_t > 1.0, 1, 0)
                    let reached = 2 * rejects + accepts
                    observe record <- C.Point(value=reached)
    return record

define tested(first : Real[Fin 2, Fin 4], second : Real[Fin 2, Fin 4], against_d : Real[Fin 2, Fin 4], against_t : Real[Fin 2, Fin 4], record : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        study_and_test(first, second, against_d, against_t, record)

# The two studied words of Fig. 1 on their first two features, (6, 1) and
# (3, 2); the target is the first word.
define recognition(d : Int[Fin 2], rejected : Bool, accepted : Bool) : Real !{} =
    let p <- design()
    let t = [6, 1]
    let words = [[6, 1], [3, 2]]
    let first <- traverse(for k : Fin 2. int(k), k -> two_probe_law(p, words[0, k], d[k], t[k]))
    let second <- traverse(for k : Fin 2. int(k), k -> two_probe_law(p, words[1, k], d[k], t[k]))
    let against_d <- traverse(for k : Fin 2. int(k), k -> class_ratios(p, d[k], d[k], t[k]))
    let against_t <- traverse(for k : Fin 2. int(k), k -> class_ratios(p, t[k], d[k], t[k]))
    let run <- tested(first, second, against_d, against_t, 2 * select(rejected, 1, 0) + select(accepted, 1, 0))
    return exp(weight_value(run[1]))

# checks/test_rem_references.py derives these values by enumerating every
# stored value in exact rational arithmetic. The source prints no law of
# records for this design.
test "the law of the four records of the Fig. 1 study against enumeration of every stored value" [numbers=float64] =
    expect recognition([2, 3], false, false) == 0.036276427664756604 within 1e-12
    expect recognition([2, 3], false, true) == 0.018858813095563396 within 1e-12
    expect recognition([2, 3], true, false) == 0.26870525293780329 within 1e-12
    expect recognition([2, 3], true, true) == 0.6761595063018766 within 1e-12

# A distractor that shares the target's value 6 at the first feature, so
# that one stored value is compared with both probes at the same value.
test "the law of the four records when the distractor shares a value with the target" [numbers=float64] =
    expect recognition([6, 3], false, false) == 0.016363207840353666 within 1e-12
    expect recognition([6, 3], false, true) == 0.53670128739744016 within 1e-12
    expect recognition([6, 3], true, false) == 0.28861847276220631 within 1e-12
    expect recognition([6, 3], true, true) == 0.158317032 within 1e-12

# A coordinate whose studied value is the value of both probes (3). A copy
# is the distractor's class and the target's class has no mass, so with
# u = (1 - 1/2)^2 = 1/4 unfilled, c = 0.7 and the base rate
# r = 0.4 (0.6)^2 = 0.144 the law is [u, (1 - u)(c + (1 - c) r), 0,
# (1 - u)(1 - c)(1 - r)] = [0.25, 0.5574, 0, 0.1926].
define shared_value_law() : Real[Fin 4] !{} =
    let p <- design()
    two_probe_law(p, 3, 3, 3)

test "a stored value that both probes share is counted as the distractor's" [numbers=float64] =
    expect shared_value_law() == [0.25, 0.5574, 0.0, 0.1926] within 1e-15

# The Fig. 1 study as a recognition model: the two words on their first two
# features, rated by the number of criteria that the odds exceed.
record FigureStudy {params : Rec.RemParams, distractor : Int[Fin 2]}

module Figure : Rec.Recognition
    export family Params : Type = FigureStudy
    export family Status : Type = Rec.Probe
    export define mass[k : Nat](p : FigureStudy, status : Rec.Probe, criteria : Real[Fin k], category : Int) : Real !{} =
        let words = [[6, 1], [3, 2]]
        case status
            Rec.Target =>
                Rec.rem_mass[2, 2, 81, k](p.params, words, [6, 1], criteria, category)
            Rec.Distractor =>
                Rec.rem_mass[2, 2, 81, k](p.params, words, p.distractor, criteria, category)

module FigureLaws = Rec.Laws(Figure)

define figure(first : Int, status : Rec.Probe, category : Int) : Real !{} =
    let p <- design()
    Figure.mass[5]({params = p, distractor = [first, 3]}, status, [0.5, 0.8, 1.0, 1.5, 3.0], category)

define target_hit() : Real !{} =
    let p <- design()
    FigureLaws.rate[5]({params = p, distractor = [2, 3]}, Rec.Target, [1.0, 1.0, 1.0, 1.0, 1.0], 5)

# checks/test_rem_references.py derives these values by enumerating every
# stored value in exact rational arithmetic.
test "the rated REM law of the Fig. 1 study against exact rational arithmetic" [numbers=float64] =
    expect figure(2, Rec.Target, 0) == 0.21962550959625832 within 1e-12
    expect figure(2, Rec.Target, 3) == 0.145269657 within 1e-12
    expect figure(2, Rec.Target, 5) == 0.53527366239744 within 1e-12
    expect figure(2, Rec.Distractor, 0) == 0.72735244022016 within 1e-12
    expect figure(2, Rec.Distractor, 1) == 0.17270272627968 within 1e-12
    expect figure(2, Rec.Distractor, 5) == 0.00596827185984 within 1e-12
    expect figure(6, Rec.Distractor, 0) == 0.3506520035260758 within 1e-12
    expect figure(6, Rec.Distractor, 2) == 0.019648082716130562 within 1e-12
    expect figure(6, Rec.Distractor, 5) == 0.536603978077248 within 1e-12

# The joint law of the Fig. 1 records gives a hit with probability
# 0.018858813095563396 + 0.6761595063018766.
test "the rate of the target above one is the hit rate of the joint law" [numbers=float64] =
    expect target_hit() == 0.69501831939744 within 1e-12
```

The later variants each add a mechanism. REM.2 concatenates pairs and compares both half-images when one word is recognized. Flattening those halves reproduces the single-word odds, while recalling the word's associate requires the identity of the pair. REM.3 compares the studied pair against previously encoded pairs to decide whether to add an image or to complete the strongest qualifying image, with different numbers of storage attempts in the two cases. Its component for recognition odds survives if the resulting images are given.

```qvr
# REM.2 stores a studied pair as one image of both words. A single word is
# compared with each half, and it may be either word of an s-pair.
record Pair {first : Int[Fin 4], second : Int[Fin 4]}

define pair_ratio(probe : Int[Fin 4], pair : Pair) : Real !{} =
    let a <- likelihood(probe, pair.first)
    let b <- likelihood(probe, pair.second)
    return 0.5 * (a + b)

module Pairs : A.TraceMemory
    export family Trace : Type = Pair
    export family Cue : Type = Int[Fin 4]
    export family Content : Type = Real
    export define zero() : Real !{} =
        return 0.0
    export define match(probe : Int[Fin 4], pair : Pair) : Real !{} =
        pair_ratio(probe, pair)
    export define accumulate(total : Real, ratio : Real, pair : Pair) : Real !{} =
        return total + ratio

module PooledPairs = A.Pooled(Pairs)

define pair_odds(probe : Int[Fin 4], pairs : D.List[Pair]) : Real !{} =
    let total <- PooledPairs.read(probe, pairs)
    let n <- D.length(pairs)
    return total / real(n)

define pair_images() : D.List[Pair] !{} =
    let empty : D.List[Pair] = D.Nil
    return D.Cons({first = [0, 1, 0, 3], second = [2, 2, 1, 0]}, D.Cons({first = [6, 0, 1, 0], second = [0, 3, 0, 4]}, empty))

define single_word_odds(target : Bool) : Real !{} =
    let pairs <- pair_images()
    if target then
        pair_odds([6, 1, 1, 3], pairs)
    else
        pair_odds([2, 3, 4, 3], pairs)

test "single-word odds over two pair images against exact rationals" [numbers=float64] =
    expect single_word_odds(false) == 0.86904166666666671 within 1e-12
    expect single_word_odds(true) == 14.401330761316872 within 1e-12
```

REM.4 thresholds the likelihood ratios of context features before pooling the word evidence. REM.5 applies that selection to extralist images, which have their own history of feature replacement in context and their own experience frequencies. With those images given, the readout with two filters has the same odds as the calculation in the source.

The variants of Appendix B implement a different single-pass rule. A feature whose original ratio is $\ell$ contributes $\ell/(b\ell+1-b)$, and images are filtered both by likelihood and by the number of represented shared coordinates before pooling. This attenuates rare matches even when the original context selection would accept the image.

The exact quotient over feature comparisons applies to the fixed design of REM.1. A port of the full study policy of REM.3 or REM.5, and fits for the other variants, remain open ([Shiffrin and Steyvers, 1997, pp. 154–157 and Appendix B](https://doi.org/10.3758/BF03209391)).

## References

- Shiffrin, R. M., & Steyvers, M. (1997). A model for recognition memory: REM—retrieving effectively from memory. *Psychonomic Bulletin & Review*, 4(2), 145–166. [doi:10.3758/BF03209391](https://doi.org/10.3758/BF03209391)
- Yonelinas, A. P. (1994). Receiver-operating characteristics in recognition memory: Evidence for a dual-process model. *Journal of Experimental Psychology: Learning, Memory, and Cognition*, 20(6), 1341–1354. [doi:10.1037/0278-7393.20.6.1341](https://doi.org/10.1037/0278-7393.20.6.1341)
