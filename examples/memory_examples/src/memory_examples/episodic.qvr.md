---
title: "Context drift and dynamic retrieval"
description: "Checked reductions of the Temporal Context Model of Howard and Kahana (2002) and of TCM-DR (Paron et al., 2025)."
---

Models of temporal context explain the order of free recall by a context vector that drifts during study and is partly reinstated by each recalled item. Whether such a model reduces to the operations of `memory_mechanisms` depends on which of its quantities must be preserved, and the two models on this page differ in that respect. This page works the two rows of the coverage table for [episodic memory](../../../../packages/memory_mechanisms/src/memory_mechanisms/coverage/episodic_memory.qvr.md): the Temporal Context Model, for which the first two outputs of recall are preserved, and its variant with dynamic retrieval, for which the item or omission is preserved together with the number of iterations of a search. Each section gives the derivation and then the block that tests it at stated parameters.

## Howard and Kahana 2002

In the original Temporal Context Model (TCM) of [Howard and Kahana (2002)](https://doi.org/10.1006/jmps.2001.1388), let the item codes $f_i$ be orthonormal and let $u_i=M^{FT}f_i$ be the input that item $i$ retrieves. `Tcm.drift` of [`memory_mechanisms.context`](../../../../packages/memory_mechanisms/src/memory_mechanisms/context.qvr.md) updates the unit context $t_i$ with a unit input $u_i$ and a rate $0<\beta<1$. An unfilled interval has no input and leaves $t$ unchanged. It thus makes no call to `Tcm.drift`, which would scale the context by $\sqrt{1-\beta^2}$ if given a zero input.

At encoding, assume that $c u_i+t_i\ne 0$, where $c$ controls the relative weight of the retrieved prior context and the context just encoded, and let $B_i=\|c u_i+t_i\|^{-1}$ and $A_i=cB_i$. Since `bind` adds the outer product of a value and a key, two calls give the updates of the two learned associations.

$$
M^{FT}_{i+1}=M^{FT}_i+\big[(A_i-1)u_i+B_i t_i\big]f_i^\top,\qquad
M^{TF}_{i+1}=M^{TF}_i+f_i t_i^\top .
$$

The first identity follows by expanding the projection onto the unit vector $f_i$ in Eq. 12. It changes only the column that $f_i$ probes in the basis of item codes, and so the inputs of orthogonal items are unchanged. The second uses the context after the item and starts each list with an empty matrix. Given matched initial matrices and the same distractor inputs, the two executions are thus equal at each study step. The effective distractor interval in the published fits is a parameter ([Howard and Kahana, 2002, Eqs. 1–12 and §4.1](https://doi.org/10.1006/jmps.2001.1388)).

At test, each eligible item $j$ has the score $a_j=f_j^\top M^{TF}t$. The choice rule of Eq. 13 is stated in terms of squared distance, and the terms common to item codes of equal norm cancel, which leaves the exponential rule of `Gumbel.probabilities` in [`memory_mechanisms.choice`](../../../../packages/memory_mechanisms/src/memory_mechanisms/choice.qvr.md) with scale $\psi/2$. Given the same first output, the context that it learned is fed back by reading $M^{FT}$ and applying `Tcm.drift`, and the categorical readout is repeated on the same eligible set.

This pair of choices preserves the probabilities of the first output and the contribution of the first transition to the lag curve, under the same analysis and the same rules of eligibility. These early outputs are what Howard and Kahana evaluate. Later recall requires further rules for editing or inhibiting repetitions, and no common clock or stopping law follows from the two draws ([Howard and Kahana, 2002, Eqs. 13–14 and §§4–5](https://doi.org/10.1006/jmps.2001.1388)).

The following block studies six orthonormal items, with or without seven distractor inputs, at $\beta = .402$, $\psi = .247$ and $c = 1$. The $\psi$ and $c$ of this page are the $\tau$ and $\gamma$ of the source, which fits $\beta = .402$ and $\tau = .247$ (§4.1.3) and fixes $\gamma$ at 1 without fitting it. The block states the opening of recall as a program whose weight is the probability of the first two outputs. It states the rule of Eq. 12 twice, with the projection operators of the source and as one increment to the column that the item probes. The property checks that the two give the same probability of the first two outputs at the listed pairs of outputs, and the test compares four such probabilities with values computed from the equations of the source, each to within $10^{-12}$ in double precision.

```qvr
import std.weights as Weights
import memory_mechanisms.association as A
import memory_mechanisms.context as C
import memory_mechanisms.choice as R

object Trial : FinSet 1

# Six orthonormal items. Context has a unit initial state e0, one
# preexperimental context e(1 + i) for each item, and seven directions for
# distractor inputs. beta = .402 and psi = .247 are the beta and tau that
# the source fits in §4.1.3, and c = 1 is its gamma, which it fixes at 1.
record Study {context : Real[Fin 14], mft : Real[Fin 14, Fin 6], mtf : Real[Fin 6, Fin 14]}

define drift_rate() : Real !{} =
    return 0.402

define sensitivity() : Real !{} =
    return 0.247

define item(i : Int) : Real[Fin 6] !{} =
    return for k : Fin 6. select(int(k) == i, 1.0, 0.0)

define start() : Study !{} =
    let context = for r : Fin 14. select(r == 0, 1.0, 0.0)
    let mft = for r : Fin 14, i : Fin 6. select(int(r) == int(i) + 1, 1.0, 0.0)
    let mtf = for i : Fin 6, r : Fin 14. 0.0
    return {context = context, mft = mft, mtf = mtf}

# Eq. 12, two ways: with the projection operators of the source, and as one
# increment to the column that the item probes, by `bind`.
signature ItemToContext
    define learn(mft : Real[Fin 14, Fin 6], f : Real[Fin 6], input : Real[Fin 14], context : Real[Fin 14]) : Real[Fin 14, Fin 6] !{}

# A = c B and B = 1 / |c input + context| (Eqs. 8 to 10), with c = 1.
define gains(input : Real[Fin 14], context : Real[Fin 14]) : Real[Fin 2] !{} =
    let c = 1.0
    let joined = c * input + context
    let size = sum(joined * joined)
    let b = 1.0 / sqrt(size)
    return [c * b, b]

module Projection : ItemToContext
    export define learn(mft : Real[Fin 14, Fin 6], f : Real[Fin 6], input : Real[Fin 14], context : Real[Fin 14]) : Real[Fin 14, Fin 6] !{} =
        let ab <- gains(input, context)
        let along = outer(f, f)
        let rest = for x : Fin 6, y : Fin 6. select(x == y, 1.0, 0.0) - along[x, y]
        return matmul(mft, rest) + ab[0] * matmul(mft, along) + ab[1] * outer(context, f)

module Increment : ItemToContext
    export define learn(mft : Real[Fin 14, Fin 6], f : Real[Fin 6], input : Real[Fin 14], context : Real[Fin 14]) : Real[Fin 14, Fin 6] !{} =
        let ab <- gains(input, context)
        A.Matrix.bind[14, 6](mft, f, (ab[0] - 1.0) * input + ab[1] * context, 1.0)

# One study item: the retrieved input, drift (Eqs. 5 to 7), the
# context-to-item association (Eq. 1) and the item-to-context rule.
define encode(module L : ItemToContext, s : Study, i : Int) : Study !{} =
    let beta <- drift_rate()
    let f <- item(i)
    let input <- A.Matrix.read[14, 6](s.mft, f)
    let context <- C.Tcm.drift[14](s.context, input, beta)
    let mtf <- A.Matrix.bind[6, 14](s.mtf, context, f, 1.0)
    let mft <- L.learn(s.mft, f, input, context)
    return {context = context, mft = mft, mtf = mtf}

# A distractor input is a new direction; the matrices are unchanged.
define distract(s : Study, k : Int, distractors : Int) : Study !{} =
    let beta <- drift_rate()
    let input = for r : Fin 14. select(int(r) == 7 + k, 1.0, 0.0)
    let context <- C.Tcm.drift[14](s.context, input, beta)
    if k < distractors then
        return {context = context, mft = s.mft, mtf = s.mtf}
    else
        return s

define studied(module L : ItemToContext, distractors : Int) : Study !{} =
    let first <- start()
    let listed <- fold(for i : Fin 6. int(i), first, s -> i -> encode(L, s, i))
    fold(for k : Fin 7. int(k), listed, s -> k -> distract(s, k, distractors))

# Eq. 14 over the eligible items: the exponential rule with scale psi / 2.
define choice(s : Study, cue : Real[Fin 14], eligible : Real[Fin 6]) : Real[Fin 6] !{} =
    let psi <- sensitivity()
    let activation <- A.Matrix.read[6, 14](s.mtf, cue)
    let scale : R.Scale = {spread = psi / 2.0}
    let all <- R.Gumbel.probabilities[6](scale, activation)
    return all * eligible / sum(all * eligible)

define first_law(s : Study) : Real[Fin 6] !{} =
    choice(s, s.context, for i : Fin 6. 1.0)

# After the first output k, its retrieved context drives the drift, and the
# second output is chosen among the other items.
define second_law(s : Study, k : Int) : Real[Fin 6] !{} =
    let beta <- drift_rate()
    let f <- item(k)
    let input <- A.Matrix.read[14, 6](s.mft, f)
    let cue <- C.Tcm.drift[14](s.context, input, beta)
    choice(s, cue, for i : Fin 6. select(int(i) == k, 0.0, 1.0))

# The opening of recall from the studied state: the first output is chosen
# from the end-of-list context, its retrieved context drives the drift, and
# the second output is chosen from the drifted context.
program opening(s : Study, first : Fin 6, second : Fin 6) : Trial -> Trial
    let one <- first_law(s)
    observe first <- Categorical(probs=one)
    let two <- second_law(s, int(first))
    observe second <- Categorical(probs=two)
    let output = int(second)
    return output

define opening_weight(module L : ItemToContext, distractors : Int, first : Int, second : Int) : Real !{} =
    let s <- studied(L, distractors)
    let run <- weighed(s, first, second)
    return exp(weight_value(run[1]))

define weighed(s : Study, first : Int, second : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        opening(s, from_int[Fin 6](first), from_int[Fin 6](second))

property "the increment to one column is the projection rule of Eq. 12" [numbers=float64] forall (distractors : Int in [0, 7], first : Int in [0, 2, 5], second : Int in [1, 4]) =
    expect opening_weight(Increment, distractors, first, second) == opening_weight(Projection, distractors, first, second) within 1e-12

test "the first two outputs against the equations of the source" [numbers=float64] =
    expect opening_weight(Increment, 0, 5, 4) == 0.210568864946092706434 within 1e-12
    expect opening_weight(Increment, 0, 2, 5) == 0.028451867045843533046 within 1e-12
    expect opening_weight(Increment, 7, 5, 4) == 0.122225807219070677303 within 1e-12
    expect opening_weight(Increment, 7, 2, 3) == 0.031932930746724266401 within 1e-12
```

## Paron et al. 2025

The temporal-context-based model of dynamic retrieval (TCM-DR) of [Paron et al. (2025)](https://doi.org/10.1016/j.jmp.2025.102957) has a different context update. It uses a nonnegative association matrix $M$ and a context $c$ normalized in $L^1$. Let $C=M D_{\rm col}^{-1}$ and $B=M^\top D_{\rm row}^{-1}$, where the diagonal matrices contain the column sums and the row sums of $M$, all assumed positive.

At encoding, $C$ is applied to the indicator of the item, $c$ moves toward that input by a convex combination with rate $\zeta$, and the resulting context is bound with the primacy gain $\phi_t$. The two reads and the bind are the package's matrix operations. The convex combination is `Convex.drift`, which preserves unit $L^1$ mass on this domain and generally differs from the rule of `Tcm.drift`, which preserves unit $L^2$ length. The matrix must be kept unnormalized during encoding, since later increments interact with its scale ([Paron et al., 2025, Eqs. 1–7](https://doi.org/10.1016/j.jmp.2025.102957)).

For a matrix that is fixed within a search, write $h=Bc$ for the unsharpened features and $F(h)=h^{\odot\eta}/\sum_j h_j^\eta$ for their sharpening. Applying $B$ to the convex context update gives the update of the state in feature space.

$$
h'=(1-\zeta)h+\zeta BC F(h).
$$

Proportional choice on the powered scores computes the same positive power normalization, and no draw is taken from the resulting vector. The recurrence eliminates the context within an uninterrupted search while preserving every iterate of $h$ and $F(h)$. With matched initialization, matched thresholds for stopping and decision, and the same deadline on iterations, it thus preserves the item or omission together with the number of iterations taken. This is stronger than matching the terminal fixed point, since the recurrence also preserves how early the thresholds are met.

The following block encodes four items into a matrix that starts with ones on the diagonal and $.1$ elsewhere, at $\zeta = .3$ with primacy gains $(2, 1.5, 1.25, 1)$, and runs one search in each of the two spaces under the response rule of Table 1 of Paron et al., here with a deadline of 40 updates. A search has converged once its sharpened features move less than $.001$ in $L^1$ from the previous update. A converged search reports the item of the largest feature if that feature exceeds $.8$ and omits a report otherwise. A search that has not converged reports early if its largest feature exceeds $.999$, and it omits a report at the deadline. The property checks that the two searches give the same item or omission, the same number of updates, and the same stopping strength, from two starting items and at $\eta = 4$, $5$, $8$, and $20$. The test compares the outcomes of the search in feature space with an independent iteration of the context, again to within $10^{-12}$. Its cases are a report at convergence, an omission at convergence, an omission at the deadline, and an early report. A last test checks that the first update of a search does not converge even when its features equal those from which the search starts, since no update precedes it.

```qvr
# Four items. The association matrix M has a row per context feature and a
# column per item, and starts with ones on the diagonal and .1 elsewhere;
# zeta = .3 and primacy gains (2, 1.5, 1.25, 1). The response rule is the
# one of Table 1 of Paron et al.: convergence below .001, a threshold of .8
# at convergence and of .999 before it, here with a deadline of 40 updates.
# One search is run; the suppression of a reported item's column before the
# next search is not implemented on this page.
record Encoded {context : Real[Fin 4], store : Real[Fin 4, Fin 4]}

define rate() : Real !{} =
    return 0.3

# C = M D_col^-1 and B = M^T D_row^-1.
define forward(m : Real[Fin 4, Fin 4]) : Real[Fin 4, Fin 4] !{} =
    let columns = sum(m, axis=0)
    return for r : Fin 4, j : Fin 4. m[r, j] / columns[j]

define backward(m : Real[Fin 4, Fin 4]) : Real[Fin 4, Fin 4] !{} =
    let rows = sum(m, axis=1)
    return for j : Fin 4, r : Fin 4. m[r, j] / rows[r]

# Encoding: the context moves toward C e_i by a convex step and is bound to
# item i with the primacy gain.
define encode_item(s : Encoded, i : Int) : Encoded !{} =
    let zeta <- rate()
    let gains = [2.0, 1.5, 1.25, 1.0]
    let f = for k : Fin 4. select(int(k) == i, 1.0, 0.0)
    let reads <- forward(s.store)
    let input <- A.Matrix.read[4, 4](reads, f)
    let context <- C.Convex.drift[4](s.context, input, zeta)
    let store <- A.Matrix.bind[4, 4](s.store, f, context, gains[i])
    return {context = context, store = store}

define encoded() : Encoded !{} =
    let store = for r : Fin 4, j : Fin 4. select(r == j, 1.0, 0.1)
    let first = {context = for r : Fin 4. 0.25, store = store}
    fold(for i : Fin 4. int(i), first, s -> i -> encode_item(s, i))

define sharpen(h : Real[Fin 4], eta : Real) : Real[Fin 4] !{} =
    let powered = exp(eta * log(h))
    return powered / sum(powered)

# A search's state: the coordinates it iterates, the sharpened features of
# the previous update, whether it is still searching, has reported an item
# or has omitted a report, and the number of updates and the largest
# sharpened feature when it stopped.
record Probe {at : Real[Fin 4], last : Real[Fin 4], result : <searching, omitted, reported : Int>, updates : Real, strength : Real}

signature Search
    define search(m : Real[Fin 4, Fin 4], start : Real[Fin 4], eta : Real) : Probe !{}

define searching(at : Real[Fin 4], last : Real[Fin 4]) : Probe !{} =
    let result : <searching, omitted, reported : Int> = <searching>
    return {at = at, last = last, result = result, updates = 0.0, strength = 0.0}

# One update of a search that has not stopped. The features have converged
# once they move less than .001 in L1 from the previous update; a converged
# search reports the item of the largest feature if it exceeds .8 and omits
# a report otherwise. A search that has not converged reports early if its
# largest feature exceeds .999, omits at the deadline, and otherwise moves.
define advance(state : Probe, features : Real[Fin 4], moved : Real[Fin 4], k : Int) : Probe !{} =
    let top = max(features)
    let best = int(argmax(features))
    let converged = k > 0 && sum(abs(features - state.last)) < 0.001
    let reported : <searching, omitted, reported : Int> = <reported = best>
    let omitted : <searching, omitted, reported : Int> = <omitted>
    case state.result
        searching =>
            if converged then
                if top > 0.8 then
                    return {at = state.at, last = features, result = reported, updates = real(k), strength = top}
                else
                    return {at = state.at, last = features, result = omitted, updates = real(k), strength = top}
            else
                if top > 0.999 then
                    return {at = state.at, last = features, result = reported, updates = real(k), strength = top}
                else
                    if k == 40 then
                        return {at = state.at, last = features, result = omitted, updates = real(k), strength = top}
                    else
                        searching(moved, features)
        omitted =>
            return state
        reported(i) =>
            return state

# Context space: c' = (1 - zeta) c + zeta C F(B c).
module ContextSpace : Search
    export define search(m : Real[Fin 4, Fin 4], start : Real[Fin 4], eta : Real) : Probe !{} =
        let first <- searching(start, start)
        fold(for k : Fin 41. int(k), first, state -> k -> context_step(m, eta, state, k))

define context_step(m : Real[Fin 4, Fin 4], eta : Real, state : Probe, k : Int) : Probe !{} =
    let zeta <- rate()
    let reads <- forward(m)
    let back <- backward(m)
    let c = state.at
    let features <- sharpen(matmul(back, c), eta)
    advance(state, features, (1.0 - zeta) * c + zeta * matmul(reads, features), k)

# Feature space: h' = (1 - zeta) h + zeta B C F(h), from h = B c.
module FeatureSpace : Search
    export define search(m : Real[Fin 4, Fin 4], start : Real[Fin 4], eta : Real) : Probe !{} =
        let back <- backward(m)
        let h = matmul(back, start)
        let first <- searching(h, h)
        fold(for k : Fin 41. int(k), first, state -> k -> feature_step(m, eta, state, k))

define feature_step(m : Real[Fin 4, Fin 4], eta : Real, state : Probe, k : Int) : Probe !{} =
    let zeta <- rate()
    let reads <- forward(m)
    let back <- backward(m)
    let h = state.at
    let features <- sharpen(h, eta)
    advance(state, features, (1.0 - zeta) * h + zeta * matmul(back, matmul(reads, features)), k)

define probed(module S : Search, start : Int, eta : Real) : Probe !{} =
    let e <- encoded()
    let c = select(start == 0, e.context, [0.1, 0.2, 0.5, 0.2])
    S.search(e.store, c, eta)

# The outcome of a search: one for each item it reports, zero for every
# other item and for an omission, then the updates and the stopping
# strength.
define outcome(module S : Search, start : Int, eta : Real) : Real[Fin 6] !{} =
    let state <- probed(S, start, eta)
    let items <- reported_items(state)
    return [items[0], items[1], items[2], items[3], state.updates, state.strength]

define reported_items(state : Probe) : Real[Fin 4] !{} =
    case state.result
        reported(i) =>
            return for k : Fin 4. select(int(k) == i, 1.0, 0.0)
        searching =>
            return for k : Fin 4. 0.0
        omitted =>
            return for k : Fin 4. 0.0

define omitted(module S : Search, start : Int, eta : Real) : Bool !{} =
    let state <- probed(S, start, eta)
    case state.result
        omitted =>
            return true
        searching =>
            return false
        reported(i) =>
            return false

property "the feature-space recurrence keeps the item, the latency and the stopping strength" [numbers=float64] forall (start : Int in [0, 1], eta : Real in [4.0, 5.0, 8.0, 20.0]) =
    expect outcome(FeatureSpace, start, eta) == outcome(ContextSpace, start, eta) within 1e-12

# The first update has no update before it, so it does not converge even
# when its features equal the ones the search starts from: a search that
# starts at uniform features moves on, and its stopping strength stays zero.
define first_update_strength(features : Real[Fin 4]) : Real !{} =
    let start <- searching(features, features)
    let next <- advance(start, features, features, 0)
    return next.strength

test "the first update of a search does not converge" [numbers=float64] =
    expect first_update_strength([0.25, 0.25, 0.25, 0.25]) == 0.0 within 0

# A report at convergence from each start at eta = 5, an omission at
# convergence at eta = 4, an omission at the deadline of a search that
# oscillates at eta = 8, and early reports at eta = 20.
test "one search under the response rule of Paron et al. against an independent iteration of the context" [numbers=float64] =
    expect outcome(FeatureSpace, 0, 5.0) == [1.0, 0.0, 0.0, 0.0, 26.0, 0.88885110494893470551] within 1e-12
    expect outcome(FeatureSpace, 1, 5.0) == [1.0, 0.0, 0.0, 0.0, 33.0, 0.88894189775012123803] within 1e-12
    expect omitted(FeatureSpace, 0, 4.0)
    expect outcome(FeatureSpace, 0, 4.0) == [0.0, 0.0, 0.0, 0.0, 33.0, 0.75163839051501348057] within 1e-12
    expect omitted(FeatureSpace, 1, 8.0)
    expect outcome(FeatureSpace, 1, 8.0) == [0.0, 0.0, 0.0, 0.0, 40.0, 0.80296634292856452592] within 1e-12
    expect outcome(FeatureSpace, 0, 20.0) == [1.0, 0.0, 0.0, 0.0, 3.0, 0.99972204256067762765] within 1e-12
    expect outcome(FeatureSpace, 1, 20.0) == [0.0, 0.0, 1.0, 0.0, 0.0, 0.99931554061952428364] within 1e-12
```

An adaptive recall experiment must retain $c$ at the boundaries between searches if it suppresses a column and recomputes $B$, since two contexts with the same old $Bc$ need not agree under the recomputed read map ([Paron et al., 2025, Eqs. 8–11 and Table 1](https://doi.org/10.1016/j.jmp.2025.102957)).

Paron et al. give .8 in Table 1 for the threshold on a converged item, and the block uses it together with the early threshold of that table. After each successful retrieval, their free-recall simulation suppresses the column of the item just recalled to near zero. The block runs one search and implements no suppression between searches. The equality above thus concerns a single search, and for a sequence of searches it is conditional on the same suppression of the column and the same schedule of restarts.

Continuous variability in the pre-experimental associations and context, which the calibration uses, requires marginalizing over initial states. A finite fixture can preserve a finite mixture over fixed initial states. The fitted distribution with uniform continuous initial draws and the comparison with diffusion are further claims that the equality does not address ([Paron et al., 2025, §§4–5](https://doi.org/10.1016/j.jmp.2025.102957)).

## References

- Howard, M. W., & Kahana, M. J. (2002). A distributed representation of temporal context. *Journal of Mathematical Psychology*, 46(3), 269–299. [doi:10.1006/jmps.2001.1388](https://doi.org/10.1006/jmps.2001.1388)
- Paron, M. D., Paron, J. D., & Kahana, M. J. (2025). A dynamic model of context-based retrieval. *Journal of Mathematical Psychology*, 127, 102957. [doi:10.1016/j.jmp.2025.102957](https://doi.org/10.1016/j.jmp.2025.102957)
