---
title: "Summaries of memory for retrieval"
---

A model of memory that stores every episode takes time proportional to the size of its store at each retrieval inside a parser or a task, since each retrieval compares the cue with the entire store. For some models, a summary of fixed size gives exactly the same predictions. Whether it does depends on what the retrieval reports, because a summary that preserves the probability of a target can lose the information needed to say which item was retrieved.

This page derives such summaries for three models. The first scores the phrases held by a parser by their recency and by whether their category matches the cue, and it is used in the [recording examples of Parser Linking](https://github.com/aaronstevenwhite/parser-linking/blob/v0.1.0/examples/recordings/neural/FACTORIAL.md#retrieval). The second is the echo of MINERVA 2, and the third is a binary Hopfield network, in which retrieval updates its own cue. [Composing cognitive models](../../../cognitive_interface/src/cognitive_interface/composition.qvr.md#when-one-model-can-replace-another) gives the condition for exchanging one model for another inside a larger model.

## Cue-dependent superposition

Let a finite store contain occurrences $(x_i,v_i)$, with keys $x_i$ and vectors $v_i$. Suppose that the evidence for a cue $q$ is a sum of the vectors, each weighted by a match that factors through finitely many features,

$$
E(q)=\sum_i \kappa(q,x_i)v_i,\qquad
\kappa(q,x)=\psi(q)^\top\phi(x).
\tag{1}
$$

The maps $\phi$ and $\psi$ may be nonlinear, but their dimension is fixed and does not depend on the number of occurrences. With the matrix $B=\sum_i v_i\phi(x_i)^\top$, distributing the product over the sum gives $E(q)=B\psi(q)$ for every cue, and storing a further occurrence adds one outer product to $B$. This is the first claim of [Reductions between models](reductions.qvr.md#cue-dependent-superposition), which writes the keys as $k_i$, gives each occurrence a gain $g_i$, and uses one feature map for keys and cues. Any observation that depends only on the evidence is thus unchanged if the store is replaced by $B$.

The assumption of finitely many features cannot be dropped. Suppose that the vectors are scalars and that an additive summary of dimension $d$ answers every cue by a linear readout. On a store with one occurrence of value one, the summary followed by the readout is a factorization of $\kappa$, and so the functions $q\mapsto\kappa(q,x)$ span a space of dimension at most $d$.

A nonlinear step, such as normalization or a criterion, may follow the sum. In a task that adapts to the responses, the summary must also support every intervention that the task allows, such as the removal of an item.

## Recency and category match

Suppose that a parser holds a set of moved phrases and must retrieve one of them when it reaches a selector of category $c$. Let $a_i$ be the number of words since phrase $i$ was introduced and $F_i$ its set of category features. Each phrase has the weight

$$
b_i=(1+a_i)^{-\alpha},\qquad
w_i(c)=b_i\exp(\beta\,\mathbf 1_{c\in F_i})
      =b_i\bigl(1+(e^\beta-1)\mathbf 1_{c\in F_i}\bigr),
\tag{2}
$$

and it is retrieved with probability $w_i(c)/\sum_j w_j(c)$, so that phrases that do not match the cue compete as well. The Parser Linking examples take $\alpha=1$ and either $\beta=1$ or $\beta=0$, the second of which leaves recency alone. [`memory_mechanisms.choice.Gumbel.probabilities`](choice.qvr.md#choosing-among-alternatives) computes these probabilities from the scores $\log w_i(c)$ at scale one.

The match in (2) has the form of (1) if the number of categories is finite. The features of the cue are a constant and an indicator of its category, and those of a phrase are a constant and an indicator of each category in $F_i$. For a nonempty set of phrases, the sums $W=\sum_i b_i$ and $W_c=\sum_{i:c\in F_i} b_i$ give the denominator $Z_c=W+(e^\beta-1)W_c$. A target $j$ whose age and features are known then has probability $w_j(c)/Z_c$, as before. With the further sums $L=\sum_i b_i\log b_i$ and $L_c=\sum_{i:c\in F_i}b_i\log b_i$, the entropy is

$$
H_c=\log Z_c-
\frac{L+(e^\beta-1)L_c+\beta e^\beta W_c}{Z_c},
\tag{3}
$$

which follows from $H_c=\log Z_c-\sum_i w_i(c)\log w_i(c)/Z_c$.

These sums preserve the surprisal of the target and the entropy for each analysis that the parser holds, but they do not say which phrase was retrieved. If the parser needs to know, the summary must keep one weight for each phrase. The surprisal and the entropy are nonlinear in the probabilities, and so they are computed for each analysis before any average over analyses is taken.

The summary is exact at the time of one request, but it cannot be carried forward as the phrases age. With $\alpha=1$, a phrase of age $a$ contributes $1/(1+a+d)$ after $d$ more words. For distinct ages, these functions of $d$ are linearly independent: multiplying a vanishing combination of them by the common denominator gives a polynomial with infinitely many roots, and evaluating it at $d=-1-a$ shows that the coefficient for age $a$ is zero. Thus no additive summary of fixed dimension with a linear readout gives the weights of arbitrary sets of phrases at all later times.

### Two phrases

Suppose that two phrases are held, that the target was introduced one word ago and the other three words ago, and that $\alpha=\beta=1$. If only the target matches the cue, its probability is

$$
\frac{e/2}{e/2+1/4}=\frac{2e}{2e+1}\approx 0.84464,
\tag{4}
$$

and if both match, it is $2/3$. The two cases have the same number of held phrases, and so a measure that counts held phrases assigns them the same value, though the retrieval model distinguishes them.

The following block computes both values with the Gumbel rule of `memory_mechanisms.choice` at scale one, and its two tests check them to within $10^{-14}$ in double precision.

```qvr
import memory_mechanisms.choice as Memory

# The probability of the target, introduced one word ago, against a phrase
# introduced three words ago, at alpha = beta = 1.
define target(distractor_match : Real) : Real !{} =
    let ages = [1.0, 3.0]
    let matches = [1.0, distractor_match]
    let unit_scale : Memory.Scale = {spread = 1.0}
    let probabilities <- Memory.Gumbel.probabilities[2](unit_scale, -log(1.0 + ages) + matches)
    return probabilities[0]

test "recency and category match give the target probability" [numbers=float64] =
    expect target(0.0) == 0.8446375965030364 within 1e-14

test "the same number of held phrases with a matching distractor changes the target probability" [numbers=float64] =
    expect target(1.0) == 0.6666666666666666 within 1e-14
```

## The echo of MINERVA 2

In [MINERVA 2](traces.qvr.md#minerva-2), let $t_i$ be a stored trace with entries in $\{-1,0,1\}$, let $S_i$ be its set of nonzero coordinates, and let $Q$ be that of the cue. The trace has weight $(q^\top t_i)^3/|S_i\cup Q|^3$ and contributes the vector $(1,t_i)$. The first component of the sum over traces is the intensity of the echo, and the rest is its content. The weights can be negative, and the echo can restore a feature that the cue lacks.

We group the traces by their set $S$ of nonzero coordinates, and let

$$
B_S=\sum_{i:S_i=S}(1,t_i)(t_i^{\otimes3})^\top,\qquad
E(q)=\sum_S\frac{B_S\,q^{\otimes3}}{|S\cup Q|^3},
\tag{5}
$$

where a term with $S\cup Q$ empty is zero, as in [`Minerva.match`](traces.qvr.md#the-echo-in-minerva-2). The second equation holds because $(q^\top t_i)^3=(q^{\otimes3})^\top t_i^{\otimes3}$ and the denominator is constant within a group. The number of groups and of cubic features depends on the number of features and is independent of the number of episodes, but the number of groups can grow exponentially with the number of features and the number of cubic features grows with its cube, and for a small store the direct sum may take fewer operations.

Storing an episode adds one outer product, that of $(1,t_i)$ with $t_i^{\otimes3}$, to the group of its trace. If the two representations use the same random masks at study, they have equal echoes at every later probe, including probes chosen in response to earlier echoes. An episode can also be removed if the vector that was stored is available, though removing an episode by its label requires a separate record of which vector it left.

A parser can use the content of an echo. Suppose that introducing a phrase stores $(e_c,n)$, where $e_c$ encodes its category and $n\in\{-1,1\}$ its number, and that a later probe $(e_c,0)$ reads the number from the sign of the last component. For the traces $(1,0,-1)$ and $(0,1,1)$ and the probe $(1,0,0)$, that component is $-1/8$ in both representations. If the parser takes the sign as its hypothesis about number, with the same rule for ties, then (5) preserves the law of the resulting parse. The encoding and the use of the echo for agreement are hypotheses about language, and the equation does not bear on them.

## Retrieval that updates its cue

In the [binary Hopfield network](association.qvr.md#binary-attractor-associations), the output of each step is part of the next cue. Let the stored patterns $t_i$ have entries in $\{-1,1\}$, and let $J$ be the matrix $\sum_i t_it_i^\top$ with its diagonal set to zero. At a state $y$, pooling the patterns directly gives $\sum_i t_i(t_i^\top y)$, and removing the contribution of each unit to itself gives $Jy$. With the same order of updates, thresholds, and rule for ties, the two computations set each unit to the same value, and so by induction the sequences of states are the same.

A common stopping rule and a common distribution over orders of updates thus give the same law of the retrieved pattern and of the number of updates. To relate the number of updates to a response time, a model must also state how long an update takes.

## Assumptions about memory and assumptions about parsing

`memory_mechanisms` provides the stores, the retrieval operations, and the response rules of theories of memory. What a parser stores, when it sends a request, and which phrases are eligible are assumptions about parsing, and they belong in an adapter beside the parser, as the [`cognitive_interface.adapters` module](../../../cognitive_interface/src/cognitive_interface/adapters.qvr.md) describes.

Beyond the two values of (4), which the block above checks, the package tests two of the facts above on small cases. The [`traces` module](traces.qvr.md) checks that two sets of traces with equal first and second moments can have echoes of opposite sign, and so moments of lower order than those in (5) are not enough. The [`association` module](association.qvr.md) checks a pattern that is completed by one update. The remaining identities of this page, including (3) and the equality of the direct and grouped forms in (5), are derived here and have no test.
