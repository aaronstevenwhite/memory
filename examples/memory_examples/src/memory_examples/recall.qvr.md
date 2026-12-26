---
title: "Buffers, searches, and positional codes in recall"
description: "Checked reductions of the recall models of Atkinson and Shiffrin (1968) and of the single-trial Start–End Model of Henson (1998)."
---

## Atkinson and Shiffrin 1968

The serial-display experiment with a single probe in [Atkinson and Shiffrin (1968)](https://doi.org/10.1016/S0079-7421%2808%2960422-3) uses eligible tokens indexed by card position, even when colors repeat. The buffer starts empty, admits every token, and once full uses the rank-weighted eviction of Experiment 4. The chapter fits three models to it.

Model I gives each resident $\theta/j$ per interval when $j$ tokens are resident, and at the probe it uses the strength $u=I\tau^{d-1}$ for accumulated information $I$ and list length $d$. If the queried card is absent from the buffer, recovery succeeds with probability $1-e^{-u}$, and a failure is followed by a guess among four colors. The most confident rating has marginal probability $1-e^{-c_1u}$ for a card outside the buffer and one for a card inside it. A joint law of confidence and accuracy would require a coupling of the two outcomes, which the chapter does not give.

Model II instead allows one copy to be stored for each item, with hazard $\theta/j$ while the item is resident. Given $m>0$ copies including the target, $R$ independent uniform searches with replacement find the target with probability $1-(1-1/m)^R$. Here $R$ is a nonnegative integer, and so the reported fit of $R=3.15$ needs a further convention for counting or interpolation.

Model III uses the same copies and may disrupt the target after each unsuccessful sample, with probability $R'$. If a target exists, sampling with replacement until the target is first encountered recovers it intact with probability $1/[1+(m-1)R']$, which is the sum of the geometric series over the samples that the target survives.

All three give a law for the single probe under their stated assumptions. The fitted position curves of the three nearly coincide, which leaves interference and search as competing explanations ([Atkinson and Shiffrin, 1968, §V.A, pp. 165–174, Figs. 25–26](https://doi.org/10.1016/S0079-7421%2808%2960422-3)).

The free-recall variants use uniform eviction once the buffer is full, replace the buffer's contents through the specified distractor schedule before the test, and preserve each item's exposure time in the buffer. Let $u_i$ be the LTS strength of item $i$, which accrues by constant transfer per second in Models I and III and by transfer divided by occupancy in Models II and IV. A search draws item $i$ from the current list with probability $w_i=u_i/\sum_k u_k$, and $r_i=1-e^{-u_i}$ is its probability of recovery.

For $R$ independent searches, Models I and II include item $i$ in recall with probability $1-(1-w_i r_i)^R$. Models III and IV instead draw a persistent mark of recoverability once for each item, with probability $r_i$, and the probability of inclusion becomes $r_i[1-(1-w_i)^R]$. These two finite constructions preserve the joint law of the recalled set and the ordered sequence of latent attempts. Emitting only first successes gives one particular order rule, with duplicates suppressed.

The code checks Models I and III on the published free-recall design ($r=4$, $\theta=.04$ per second, $R=34$), with each arithmetic operation after the list entering the buffer like an item. Model I is a program that draws the three gaps of the arithmetic after the list. Its values at the positions of S-6 agree with an independent enumeration in `checks/test_model_one_references.py`, which reproduces the sixteen Model I predictions of Table I to within .016, not to their printed rounding. A form of the program that draws the eviction time and the rank as well as the three gaps gives the same value at the first position of S-6 to within $10^{-12}$. That form runs about ten times longer, and so the tests use the form that draws the gaps alone. The code does not reproduce the chapter's summary deviation of .814. Models II and IV are not checked, since the chapter does not say whether an arithmetic operation counts toward the occupancy that divides the transfer.

Atkinson and Shiffrin compare serial-position marginals with direct recall from the buffer removed or with the recency positions excluded. The chapter leaves open a complete output policy for immediate recall, intrusions from prior lists, and physical response times ([Atkinson and Shiffrin, 1968, §V.B, pp. 175–182 and Table I](https://doi.org/10.1016/S0079-7421%2808%2960422-3)).

```qvr
import std.math as M
import std.quadrature as Q
import std.weights as Weights
import memory_mechanisms.rehearsal as B

object Trial : FinSet 1

# The buffer of Experiment 8 after a list of at most eight items: `held` is
# one for a resident item and zero otherwise, and `time[i, j]` counts the
# intervals item i spent in the buffer with j + 1 residents. Items enter in
# order and residents are ranked by age, so the rank of a resident is the
# number of residents presented before it.
record Buffer {held : Real[Fin 8], time : Real[Fin 8, Fin 5]}

# The place, by rank, of the resident that an arrival to the full buffer
# displaces.
object Place : FinSet 5

define empty_buffer() : Buffer !{} =
    return {held = for i : Fin 8. 0.0, time = for i : Fin 8, j : Fin 5. 0.0}

# Item k enters and every resident gains one interval at the new occupancy.
define enter(buffer : Buffer, k : Int) : Buffer !{} =
    let admitted = for i : Fin 8. select(int(i) == k, 1.0, buffer.held[i])
    let n = sum(admitted)
    let time = for i : Fin 8, j : Fin 5. buffer.time[i, j] + select(real(int(j) + 1) == n, admitted[i], 0.0)
    let next : Buffer = {held = admitted, time = time}
    return next

# The first five items of the list fill the buffer without displacing any.
define filled(d : Int) : Buffer !{} =
    let start <- empty_buffer()
    fold(for k : Fin 5. int(k), start, buffer -> k -> opened(buffer, k, d))

define opened(buffer : Buffer, k : Int, d : Int) : Buffer !{} =
    if k < d then
        enter(buffer, k)
    else
        return buffer

# Item k arrives at the full buffer: the resident of rank `place` leaves and
# item k enters. An arrival past the list leaves the buffer as it is.
define event(buffer : Buffer, k : Int, d : Int, place : Int) : Buffer !{} =
    if k < d then
        let ranks = for i : Fin 8. sum(for q : Fin 8. select(int(q) < int(i), buffer.held[q], 0.0))
        let kept = for i : Fin 8. select(buffer.held[i] > 0.0 && ranks[i] == real(place), 0.0, buffer.held[i])
        let left : Buffer = {held = kept, time = buffer.time}
        enter(left, k)
    else
        return buffer

# The displacement law of arrival k to the full buffer: the rank-weighted
# law of Experiment 4 over its five places. Past the list the place is
# never read, and the law puts its mass on the first.
define displacement(delta : Real, d : Int, k : Int) : Real[Fin 5] !{} =
    let p : B.Ranked.Params = {capacity = 5, admission = 1.0, delta = delta}
    let law <- B.Ranked.displacement[5](p, 5)
    return for q : Fin 5. select(k < d, law[q], select(q == 0, 1.0, 0.0))

# A readout of the probability of a correct report of one item of the list,
# given the buffer at the probe.
signature Readout
    define correct(buffer : Buffer, d : Int, seconds : Real, item : Int) : Real !{}

# The probe of one item under a readout. The first five items fill the
# buffer, and arrivals 5, 6 and 7 find it full, so the program draws the
# place each of them displaces, applying each arrival to the residents that
# the earlier ones left, and observes a correct report of the item. The curve is the probability of a correct report of each
# item, the expectation of its readout over the histories of the buffer.
module Probed(Model : Readout)
    program probe(d : Int, seconds : Real, delta : Real, item : Int, correct : Bool) : Trial -> Trial
        let start <- filled(d)
        let held = start.held
        let time = start.time
        let fifth <- displacement(delta, d, 5)
        let sixth <- displacement(delta, d, 6)
        let seventh <- displacement(delta, d, 7)
        marginalize a : Place <- Categorical(probs=fifth)
            let after_fifth <- event({held = held, time = time}, 5, d, a)
            let held_fifth = after_fifth.held
            let time_fifth = after_fifth.time
            marginalize b : Place <- Categorical(probs=sixth)
                let after_sixth <- event({held = held_fifth, time = time_fifth}, 6, d, b)
                let held_sixth = after_sixth.held
                let time_sixth = after_sixth.time
                marginalize c : Place <- Categorical(probs=seventh)
                    let buffer <- event({held = held_sixth, time = time_sixth}, 7, d, c)
                    let chance <- Model.correct(buffer, d, seconds, item)
                    observe correct <- Bernoulli(probs=chance)
        return correct

    define probed(d : Int, seconds : Real, delta : Real, item : Int) : Bool * LogWeight !{} =
        handle score with Weights.weigh[Bool] in
            probe(d, seconds, delta, item, true)

    define recalled(d : Int, seconds : Real, delta : Real, item : Int) : Real !{} =
        if item < d then
            let run <- probed(d, seconds, delta, item)
            return exp(weight_value(run[1]))
        else
            return 0.0

    export define curve(d : Int, seconds : Real, delta : Real) : Real[Fin 8] !{} =
        traverse(for i : Fin 8. int(i), i -> recalled(d, seconds, delta, i))

# Experiment 8, Model I: theta / j of information per interval with j
# residents, reduced by the proportion tau for each other item of the list;
# an absent card is recovered with probability 1 - exp(-I tau^(d - 1)) and
# otherwise guessed among four colours. r = 5, delta = .38, theta = 2,
# tau = .85.
module Interference : Readout
    export define correct(buffer : Buffer, d : Int, seconds : Real, item : Int) : Real !{} =
        let held = buffer.held[item]
        let information = 2.0 * sum(for j : Fin 5. buffer.time[item, j] / real(int(j) + 1))
        let recovered = 1.0 - exp(-information * exp(real(d - 1) * log(0.85)))
        return held + (1.0 - held) * (recovered + (1.0 - recovered) / 4.0)

# The most confident rating under Model I: every card in the buffer, and an
# absent card with probability 1 - exp(-c1 I tau^(d - 1)), c1 = .66.
module MostConfident : Readout
    export define correct(buffer : Buffer, d : Int, seconds : Real, item : Int) : Real !{} =
        let held = buffer.held[item]
        let information = 2.0 * sum(for j : Fin 5. buffer.time[item, j] / real(int(j) + 1))
        let rated = 1.0 - exp(-0.66 * information * exp(real(d - 1) * log(0.85)))
        return held + (1.0 - held) * rated

# Models II and III: a single copy of an item reaches LTS with probability
# theta / j per interval while none exists.
define stored(buffer : Buffer, theta : Real, k : Int) : Real !{} =
    return 1.0 - exp(sum(for j : Fin 5. buffer.time[k, j] * log(1.0 - theta / real(int(j) + 1))))

define add_copy(law : Real[Fin 9], q : Real) : Real[Fin 9] !{} =
    return for m : Fin 9. law[m] * (1.0 - q) + select(int(m) > 0, law[max(int(m) - 1, 0)] * q, 0.0)

# The law of the number of copies of the other items of the list.
define other_copies(buffer : Buffer, theta : Real, d : Int, item : Int) : Real[Fin 9] !{} =
    let copies <- traverse(for k : Fin 8. int(k), k -> stored(buffer, theta, k))
    let none = for m : Fin 9. select(m == 0, 1.0, 0.0)
    fold(for k : Fin 8. int(k), none, law -> k -> add_copy(law, select(k == item || k >= d, 0.0, copies[k])))

# Model II: R = 3 searches with replacement among the copies (the fit's
# R = 3.15 is not a count); r = 5, delta = .39, theta = .72.
define searched_copy(buffer : Buffer, d : Int, item : Int) : Real !{} =
    let own <- stored(buffer, 0.72, item)
    let law <- other_copies(buffer, 0.72, d, item)
    return own * sum(for m : Fin 9. law[m] * (1.0 - exp(3.0 * log(1.0 - 1.0 / real(int(m) + 1)))))

module Search : Readout
    export define correct(buffer : Buffer, d : Int, seconds : Real, item : Int) : Real !{} =
        let held = buffer.held[item]
        let found <- searched_copy(buffer, d, item)
        return held + (1.0 - held) * (found + (1.0 - found) / 4.0)

# Model III: each unsuccessful sample disrupts the copy with probability
# R' = .25; r = 5, delta = .38, theta = .80.
define disrupted_copy(buffer : Buffer, d : Int, item : Int) : Real !{} =
    let own <- stored(buffer, 0.8, item)
    let law <- other_copies(buffer, 0.8, d, item)
    return own * sum(for m : Fin 9. law[m] / (1.0 + real(int(m)) * 0.25))

module Disruption : Readout
    export define correct(buffer : Buffer, d : Int, seconds : Real, item : Int) : Real !{} =
        let held = buffer.held[item]
        let found <- disrupted_copy(buffer, d, item)
        return held + (1.0 - held) * (found + (1.0 - found) / 4.0)

module InterferenceCurve = Probed(Interference)
module ConfidentCurve = Probed(MostConfident)
module SearchCurve = Probed(Search)
module DisruptionCurve = Probed(Disruption)

# The expected curves come from checks/test_buffer_references.py, which
# enumerates every buffer history of Experiment 8 under Models I, I's most
# confident rating, II and III and checks them here.
test "the serial-position curves of Experiment 8 against enumeration of the whole buffer" [numbers=float64] =
    expect InterferenceCurve.curve(8, 2.0, 0.38) == [0.8712916779949835, 0.7924520995471598, 0.7734796629534191, 0.7969068829106077, 0.837409294696559, 0.9049372983146753, 0.9592196546927174, 0.9999999999999996] within 1e-12
    expect ConfidentCurve.curve(8, 2.0, 0.38) == [0.7102706204965215, 0.6204664315069323, 0.6255384380517164, 0.6863647058921304, 0.7616136727203601, 0.8642323447458657, 0.9432031543909499, 0.9999999999999996] within 1e-12
    expect SearchCurve.curve(7, 2.0, 0.39) == [0.795861871524617, 0.7756477128369268, 0.8130683415851434, 0.8605694610973994, 0.9018982297551228, 0.9594305453007088, 1.0000000000000002, 0.0] within 1e-12
    expect DisruptionCurve.curve(7, 2.0, 0.38) == [0.7901214013720443, 0.7785675793239868, 0.8146338456142979, 0.8595067597117211, 0.8991583546176831, 0.957729804591984, 1.0, 0.0] within 1e-12

# Free recall under Model I (r = 4, theta = .04 per second, R = 34). Every
# item enters the buffer, and once the buffer is full each arrival evicts a
# uniformly chosen place. In the chapter, the arithmetic after the list
# knocks items out at the same rate as new incoming items: each operation enters
# the buffer like an item and evicts a uniformly chosen place, a resident or
# an earlier operation. A resident gains theta for each second it stays.
#
# After the list the four places are full; with k places hit by the
# arithmetic, the next new place is hit after a geometric number of
# operations with success (4 - k) / 4, so the three gaps after the first
# hit have successes 3/4, 1/2 and 1/4. A resident gains one interval for
# each operation before the one that hits its place, so the residents gain
# 0, a + 1, a + b + 2 and a + b + c + 3 intervals by rank, and the total gain
# is 3 (a + 1) + 2 (b + 1) + c + 1.
#
# The gaps are drawn with at most 12, 24 and 57 failures; each truncated
# law is normalized, which moves no probability by more than 3e-7.
object FirstGap : FinSet 13
object SecondGap : FinSet 25
object ThirdGap : FinSet 58

# The probability that R searches recover an item of strength u, found with
# probability w on each search: recovery drawn afresh at each hit (Model I)
# or recoverability fixed once for the item (Model III), for each entry of
# w and u.
define included[n : Nat](w : Real[Fin n], u : Real[Fin n], dependent : Bool) : Real[Fin n] !{} =
    let recovery = 1.0 - exp(-u)
    let fixed = recovery * (1.0 - exp(34.0 * log(1.0 - w)))
    let fresh = 1.0 - exp(34.0 * log(1.0 - w * recovery))
    return select(dependent, fixed, fresh)

# A geometric count of failures with the given success, truncated to m values.
define gap[m : Nat](success : Real) : Real[Fin m] !{} =
    return for x : Fin m. success * exp(real(int(x)) * log(1.0 - success))

# The recall of item i of a list of d at the given seconds per item. The
# three gaps of the arithmetic are drawn and summed out; given them, the
# item is evicted after surviving h later arrivals of the list, each with
# probability `stay`, or stays through the list at a uniformly drawn rank.
# An item that enters an unfilled buffer stays 4 - i intervals before the
# first eviction, and a later item one.
program arithmetic_recall(first : Real[Fin 13], second : Real[Fin 25], third : Real[Fin 58], stay : Real, i : Int, d : Int, seconds : Real, dependent : Bool, recalled : Int) : Trial -> Trial
    let theta = 0.04 * seconds
    let start = select(i < 4, 4 - i, 1)
    let later = select(i < 4, d - 4, d - 1 - i)
    let listed = real(4 * d - 6)
    let leaves = for h : Fin 40. select(int(h) < later, exp(real(int(h)) * log(stay)) * (1.0 - stay), 0.0)
    let held = for h : Fin 40. real(start + int(h))
    let survives = exp(real(later) * log(stay))
    marginalize a : FirstGap <- Categorical(probs=first)
        marginalize b : SecondGap <- Categorical(probs=second)
            marginalize c : ThirdGap <- Categorical(probs=third)
                let total = real(3 * (a + 1) + 2 * (b + 1) + c + 1)
                let kept = real(start + later) + [0.0, real(a + 1), real(a + b + 2), real(a + b + c + 3)]
                let shares = for h : Fin 40. select(int(h) < later, held[h] / (listed + total), 0.0)
                let leaving <- included(shares, theta * held, dependent)
                let staying <- included(kept / (listed + total), theta * kept, dependent)
                let chance = sum(leaves * leaving) + survives * 0.25 * sum(staying)
                let outcome = [1.0 - chance, chance]
                observe recalled <- Categorical(probs=outcome)
    return recalled

module UniformResidence = B.Residence(B.Uniform)

define weigh_recall(i : Int, d : Int, seconds : Real, dependent : Bool) : Int * LogWeight !{} =
    let first <- gap[13](0.75)
    let second <- gap[25](0.5)
    let third <- gap[58](0.25)
    let buffer : B.Uniform.Params = {capacity = 4, admission = 1.0}
    let stay <- UniformResidence.survives[4](buffer, 0, 4)
    handle score with Weights.weigh[Int] in
        arithmetic_recall(first, second, third, stay, i, d, seconds, dependent, 1)

define item_recall(i : Int, d : Int, seconds : Real, dependent : Bool) : Real !{} =
    let run <- weigh_recall(i, d, seconds, dependent)
    return exp(weight_value(run[1]))

# Each item's recall is a run of the program, which takes about a minute
# and a half on the reference machine, so the tests run it at the six
# positions of S-6 at one second per item and at the first and last
# positions for Model III. checks/test_model_one_references.py enumerates
# the same law independently, checks it here, and checks that it gives the
# sixteen Model I predictions of Table I within .016; the computed values
# differ from the printed ones by at most .0153 (S-6-1, first position),
# most of them upward. The chapter does not say how its predictions were
# computed, and so the residual is not explained here.
define six_items(seconds : Real) : Real[Fin 6] !{} =
    traverse(for i : Fin 6. int(i), i -> item_recall(i, 6, seconds, false))

define fixed_recovery(i : Int) : Real !{} =
    item_recall(i, 6, 1.0, true)

test "the S-6 curve of Model I against an independent enumeration of the truncated law" [numbers=float64, fuel=200000000] =
    expect six_items(1.0) == [0.7553344849990587618, 0.64916087512030410968, 0.52897915784513956, 0.40885213165067577019, 0.40950106815137781288, 0.40915660898147774792] within 1e-12

test "the S-6 curve of Model III at its ends against an independent enumeration" [numbers=float64, fuel=100000000] =
    expect fixed_recovery(0) == 0.23706662278785110365 within 1e-12
    expect fixed_recovery(5) == 0.13543166133268485789 within 1e-12

# The search itself, as a program: each of the R = 34 searches samples an
# item by weight, one latent per search, and the record is that no search
# recovers the item. With miss probability 1 - r at the item, the record has
# probability (1 - w r)^R, so Model I includes the item with one minus it;
# with miss probability 0 at the item, it is (1 - w)^R, the probability
# that no search finds the item, from which Model III's inclusion follows.
object Draw : FinSet 34
object Item : FinSet 6

define strengths() : Real[Fin 6] !{} =
    return [0.2, 0.16, 0.12, 0.08, 0.08, 0.04]

program searches(weights : Real[Fin 6], miss : Real[Fin 6], missed : Bool[Fin 34], at : Int[Fin 34]) : Trial -> Trial
    marginalize found : Item <- Categorical(probs=weights) [over=Draw, reduction=logsumexp]
        observe missed : Draw <- Bernoulli(probs=miss[found]) [via=at]
    return weights

define unrecovered(miss : Real[Fin 6]) : Real !{} =
    let u <- strengths()
    let run <- searched(u / sum(u), miss)
    return exp(weight_value(run[1]))

define searched(weights : Real[Fin 6], miss : Real[Fin 6]) : Real[Fin 6] * LogWeight !{} =
    handle score with Weights.weigh[Real[Fin 6]] in
        searches(weights, miss, for k : Fin 34. true, for k : Fin 34. int(k))

define drawn_search(dependent : Bool, item : Int) : Real !{} =
    let u <- strengths()
    let recovery = 1.0 - exp(-u[item])
    let fresh = for k : Fin 6. select(int(k) == item, 1.0 - recovery, 1.0)
    let never = for k : Fin 6. select(int(k) == item, 0.0, 1.0)
    let none <- unrecovered(select(dependent, never, fresh))
    return select(dependent, recovery * (1.0 - none), 1.0 - none)

define closed_search(dependent : Bool, item : Int) : Real !{} =
    let u <- strengths()
    let p <- included[1]([u[item] / sum(u)], [u[item]], dependent)
    return sum(p)

property "the inclusion probabilities are the laws of 34 sampled searches" [numbers=float64] forall (dependent : Bool, item : Int in [0, 4]) =
    expect drawn_search(dependent, item) == closed_search(dependent, item) within 1e-12
```

## Henson 1998

The Start–End Model (SEM) of [Henson (1998)](https://doi.org/10.1006/cogp.1998.0685) gives each token two pairs of markers, one for the position of the item in its group and one for the position of the group in the list. With position $k$ and length $n$, a pair has the form $(S_0S^{k-1},E_0E^{n-k})$. The overlap of two pairs $a$ and $b$ is $\sqrt{a^\top b}\exp(-\lVert a-b\rVert_2)$.

The overlaps are multiplied over the marker pairs, and the matches of the tokens are reduced to a maximum for each type before the suppression multiplier $1-r_u$ of that type is applied. A fold over the traces that starts from a zero score for each type can implement that reduction with componentwise maxima. Addition in its place would let repeated tokens contribute extra support and would change the relative weight of the other types ([Henson, 1998, Eqs. 1–3 and B1–B4](https://doi.org/10.1006/cogp.1998.0685)).

For the single-trial variant with the phonological stage bypassed, let $m_u$ be the resulting suppressed mean score for type $u$. With independent Gaussian perturbations of common standard deviation $G_C>0$, write $f_u$ and $F_u$ for the density and the distribution function of that type's noisy score. With threshold $T_O$, the output $u$ has weight $\int_{T_O}^\infty f_u(x)\prod_{v\ne u}F_v(x)\,dx$, and an omission has weight $\prod_v F_v(T_O)$. At zero noise, the rule is the deterministic maximum against the threshold, with a matched rule for ties.

After an output, the suppression of the selected type is reset to one, the other suppression values decay by $\exp(-R_S)$, and the position advances by one. On an omission, the existing suppression values decay with the same clock. Given the paper's finite candidate vocabulary, grouping, and horizon, exact branch integrals at each history thus preserve the complete string of responses and omissions. This derivation takes the Gaussian integrals as given, and it requires no assumption that equates Gaussian competition with the Gumbel rule of `gumbel_probabilities` ([Henson, 1998, Eqs. B4–B6 and demonstrations 1–4](https://doi.org/10.1006/cogp.1998.0685)).

```qvr
# Demonstration 1: six ungrouped items, start markers S0 = 1 and S = .8, end
# markers E0 = F0 S0 = .6 and E = F S = .48, as [S0, S, E0, E].
define markers() : Real[Fin 4] !{} =
    return [1.0, 0.8, 0.6, 0.48]

# Eq. B1: the code of position i, counted from 1, in a group of n.
define code(m : Real[Fin 4], i : Int, n : Int) : Real[Fin 2] !{} =
    return [m[0] * exp(real(i - 1) * log(m[1])), m[2] * exp(real(n - i) * log(m[3]))]

# Eq. B3: the overlap of two positional codes.
define overlap(a : Real[Fin 2], b : Real[Fin 2]) : Real !{} =
    let d0 = a[0] - b[0]
    let d1 = a[1] - b[1]
    return sqrt(a[0] * b[0] + a[1] * b[1]) * exp(-sqrt(d0 * d0 + d1 * d1))

define cued(m : Real[Fin 4], p : Int, cue : Real[Fin 2]) : Real !{} =
    let token <- code(m, p + 1, 6)
    overlap(token, cue)

# The support of each item type for response j: a fold over the tokens that
# keeps, for each type, the strongest of its tokens (Eq. B4).
define support(m : Real[Fin 4], items : Int[Fin 6], j : Int) : Real[Fin 6] !{} =
    let cue <- code(m, j + 1, 6)
    let strengths <- traverse(for p : Fin 6. int(p), p -> cued(m, p, cue))
    return max(for u : Fin 6, p : Fin 6. select(items[p] == int(u), strengths[p], 0.0), axis=1)

# The race of the noisy strengths is integrated here by quadrature, since a
# race of declared clocks belongs to the chronometry package, which has no
# published version that a manifest can name.
#
# The probability that item u's noisy strength is the largest and lies in
# [a, b], by Gauss-Legendre on one panel.
define panel(means : Real[Fin 6], noise : Real, u : Int, a : Real, b : Real) : Real !{} =
    let pi <- M.pi()
    let scale = noise * sqrt(2.0 * pi)
    Q.integrate[24](x -> exp(-0.5 * (x - means[u]) * (x - means[u]) / (noise * noise)) / scale * exp(sum over v : Fin 6. select(int(v) == u, 0.0, 1.0) * log_ndtr((x - means[v]) / noise)), a, b)

define race(means : Real[Fin 6], noise : Real, u : Int, low : Real, high : Real) : Real !{} =
    let width = (high - low) / 48.0
    let parts <- traverse(for k : Fin 48. int(k), k -> panel(means, noise, u, low + real(k) * width, low + real(k + 1) * width))
    return sum(parts)

# The law of one response: the six items and, last, an omission. Without a
# threshold, the integrals start 14 noise deviations below the weakest mean.
define step_law(means : Real[Fin 6], noise : Real, thresholded : Bool, threshold : Real) : Real[Fin 7] !{} =
    let weakest = min(means)
    let strongest = max(means)
    let low = select(thresholded, threshold, weakest - 14.0 * noise)
    let high = max(low, strongest + 14.0 * noise)
    let outputs <- traverse(for u : Fin 6. int(u), u -> race(means, noise, u, low, high))
    let omission = select(thresholded, exp(sum over v : Fin 6. log_ndtr((threshold - means[v]) / noise)), 0.0)
    return [outputs[0], outputs[1], outputs[2], outputs[3], outputs[4], outputs[5], omission]

# One response of a report, observed: the state is the suppression of each
# item. Stage 4 sets the output's suppression to one and decays the others
# (Eq. B6); an omission decays them all.
program respond(state : Real[Fin 6], said : Int, law : Real[Fin 7], recovery : Real) : Trial -> Trial
    observe said <- Categorical(probs=law)
    let next = for u : Fin 6. select(int(u) == said, 1.0, state[u] * exp(-recovery))
    return next

define step(state : Real[Fin 6], j : Int, said : Int, items : Int[Fin 6], m : Real[Fin 4], noise : Real, thresholded : Bool, threshold : Real, recovery : Real) : Real[Fin 6] !{score} =
    let strengths <- support(m, items, j)
    let means = strengths * (1.0 - state)
    let law <- step_law(means, noise, thresholded, threshold)
    respond(state, said, law, recovery)

define reported(report : Int[Fin 6], noise : Real, thresholded : Bool, threshold : Real, recovery : Real) : Real[Fin 6] !{score} =
    let m <- markers()
    let items = [0, 1, 2, 3, 4, 5]
    let start = for u : Fin 6. 0.0
    fold(for j : Fin 6. int(j), start, state -> j -> step(state, j, report[j], items, m, noise, thresholded, threshold, recovery))

define report_weight(report : Int[Fin 6], noise : Real, thresholded : Bool, threshold : Real, recovery : Real) : Real !{} =
    let run <- weighed(report, noise, thresholded, threshold, recovery)
    return exp(weight_value(run[1]))

define weighed(report : Int[Fin 6], noise : Real, thresholded : Bool, threshold : Real, recovery : Real) : Real[Fin 6] * LogWeight !{} =
    handle score with Weights.weigh[Real[Fin 6]] in
        reported(report, noise, thresholded, threshold, recovery)

signature SerialReport
    define probability(report : Int[Fin 6]) : Real !{}

# The basic model: noise .08, no threshold, suppression that does not wear off.
module Basic : SerialReport
    export define probability(report : Int[Fin 6]) : Real !{} =
        report_weight(report, 0.08, false, 0.0, 0.0)

# With suppression that wears off at RS = .5 and an output threshold of .35.
module Omitting : SerialReport
    export define probability(report : Int[Fin 6]) : Real !{} =
        report_weight(report, 0.08, true, 0.35, 0.5)

define first_law(u : Int, thresholded : Bool) : Real !{} =
    let m <- markers()
    let strengths <- support(m, [0, 1, 2, 3, 4, 5], 0)
    let law <- step_law(strengths, 0.08, thresholded, 0.35)
    return law[u]

property "the law of the first response sums to one" [numbers=float64] forall (thresholded : Bool) =
    expect first_law(0, thresholded) + first_law(1, thresholded) + first_law(2, thresholded) + first_law(3, thresholded) + first_law(4, thresholded) + first_law(5, thresholded) + first_law(6, thresholded) == 1.0 within 1e-12

test "the first response against independent quadrature" [numbers=float64] =
    expect first_law(0, true) == 0.99107053815334501197 within 1e-12
    expect first_law(1, true) == 0.008897252262021725297 within 1e-12
    expect first_law(2, true) == 0.000032079373206496271114 within 1e-12

test "whole reports against independent quadrature" [numbers=float64] =
    expect Basic.probability([0, 1, 2, 3, 4, 5]) == 0.56797845074432990886 within 1e-12
    expect Omitting.probability([0, 1, 2, 3, 4, 5]) == 0.55660166016610053157 within 1e-12
    expect Omitting.probability([0, 2, 1, 3, 4, 5]) == 0.023972476093069436664 within 1e-12
    expect Omitting.probability([0, 1, 2, 3, 4, 6]) == 0.0000078131058900760249517 within 1e-12
    expect Omitting.probability([0, 1, 2, 3, 4, 0]) == 0.0000064761265725635523239 within 1e-12

# An omission at the third position, after which the suppression of the
# first two items decays once more before the later responses (Eq. B6).
test "a report with an omission before later responses against independent quadrature" [numbers=float64] =
    expect 1e10 * Omitting.probability([0, 1, 6, 2, 3, 4]) == 3.7517815917205497839 within 1e-6

test "the basic model recalls the list correctly on 57% of occasions, as printed" [numbers=float64] =
    expect Basic.probability([0, 1, 2, 3, 4, 5]) == 0.57 within 0.005
```

The multiple-trial simulation also uses the overlap with a decayed token context, and it recodes each successful response at its output position. A transposition on one trial thus becomes an input to the predictions of intrusions on later trials.

With phonological selection enabled, Eq. B5 reuses the noisy categorical scores and adds similarity-weighted transient activation and further noise. Passing on the categorical winner alone loses that dependence. A port must carry the activations, match the episode schedules and the limit on token retention, and integrate the two competitions jointly to predict transpositions, protrusions, phonological confusions, and omissions across trials ([Henson, 1998, demonstrations 5–6 and Eqs. B5–B9](https://doi.org/10.1006/cogp.1998.0685)).

## References

- Atkinson, R. C., & Shiffrin, R. M. (1968). Human memory: A proposed system and its control processes. In K. W. Spence & J. T. Spence (Eds.), *The Psychology of Learning and Motivation* (Vol. 2, pp. 89–195). Academic Press. [doi:10.1016/S0079-7421(08)60422-3](https://doi.org/10.1016/S0079-7421%2808%2960422-3)
- Henson, R. N. A. (1998). Short-term memory for serial order: The start-end model. *Cognitive Psychology*, 36(2), 73–137. [doi:10.1006/cogp.1998.0685](https://doi.org/10.1006/cogp.1998.0685)
