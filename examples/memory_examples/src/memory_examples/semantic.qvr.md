---
title: "Random walks on a semantic network"
description: "Checked reductions of the four network walks and the cluster-only walk of Abbott, Austerweil, and Griffiths (2015)."
---

In a semantic fluency task a person names members of a category, and what is recorded is the order of the responses and the times between them. A random walk on a semantic network predicts such a record only through the first visits of the walk to eligible nodes, and so a translation of the walk must preserve the law of those first visits and of the steps between them. This page derives and tests the row for random walks in the coverage table for [semantic and associative memory](../../../../packages/memory_mechanisms/src/memory_mechanisms/coverage/semantic_memory.qvr.md), stating each walk as a weighted relation whose weight at a record is the probability of that record.

## Abbott et al. 2015

[Abbott et al. (2015)](https://doi.org/10.1037/a0038693) compare four random walks on a semantic network. Let the columns of $M$ contain the outgoing probabilities, which are either uniform over edges or normalized association frequencies, and let the walk start with its node $v$ at the cue $c$. With indicator vectors $e_v$ and $e_c$ and a restart probability $\rho$, the vector of probabilities for the next node is $(1-\rho)Me_v+\rho Me_c$, each term of which is a `read`, and the weight of a branch is the corresponding entry.

A restarted step draws from the cue's column, so that the walk moves to a neighbor of the cue on that step. Inserting an additional observed step at the cue itself can change a first-hit time.

The state of the observation consists of the step index, the eligible labels already emitted, and the index of the last first hit. Ineligible nodes and revisits advance the step index without emitting anything, and a first hit emits the label and the number of steps elapsed. With the same fixed horizon, every path over nodes has the same product of column probabilities in the paper's walk and in the relation below, and since the map from paths to observations is deterministic, the law of the full record is the same. The cluster-only walk substitutes the column of Eq. 6, with valid denominators within and between clusters.

The following block states the walk as a weighted relation that reads one tick per step and writes what the step emits, over a network of six nodes. In the network walks, node 0 is the cue, nodes 1 to 4 are eligible responses, and node 5 is an ineligible associate, and in the cluster-only walk all six nodes are eligible, the clusters are $\{0, 1\}$ and $\{2, 3, 4, 5\}$, and $p = .25$. These networks are chosen here for the check and are not those of the paper.

The property checks that the records of five steps of each walk have total mass one at $\rho = 0$ and $\rho = 0.2$. The two tests compare the masses of six records of each walk with the values that `checks/test_semantic_references.py` derives by enumerating every path in exact rational arithmetic. All comparisons are in double precision to within $10^{-12}$.

```qvr
import std.strings as S

# Six nodes. In the network, node 0 is the cue, nodes 1 to 4 are eligible
# responses and node 5 is an ineligible associate; entry [i, j] counts how
# often i was given as an associate of j. In the cluster walk, all six nodes
# are eligible, the clusters are {0, 1} and {2, 3, 4, 5}, and p = .25.
signature Network
    define columns() : Real[Fin 6, Fin 6] !{}
    define eligible() : Real[Fin 6] !{}

define counts() : Real[Fin 6, Fin 6] !{} =
    let c : Real[Fin 6, Fin 6] = [[0.0, 1.0, 1.0, 2.0, 0.0, 1.0], [3.0, 0.0, 3.0, 1.0, 0.0, 2.0], [2.0, 4.0, 0.0, 0.0, 0.0, 2.0], [1.0, 0.0, 0.0, 0.0, 4.0, 0.0], [0.0, 0.0, 0.0, 3.0, 0.0, 0.0], [1.0, 2.0, 1.0, 0.0, 1.0, 0.0]]
    return c

# Eq. 3: each column divided by the out-degree of its node.
define normalized(w : Real[Fin 6, Fin 6]) : Real[Fin 6, Fin 6] !{} =
    let totals = sum(w, axis=0)
    return for i : Fin 6, j : Fin 6. w[i, j] / totals[j]

define responses() : Real[Fin 6] !{} =
    return [0.0, 1.0, 1.0, 1.0, 1.0, 0.0]

module Uniform : Network
    export define columns() : Real[Fin 6, Fin 6] !{} =
        let c <- counts()
        normalized(select(c > 0.0, 1.0, 0.0))
    export define eligible() : Real[Fin 6] !{} =
        responses()

module Weighted : Network
    export define columns() : Real[Fin 6, Fin 6] !{} =
        let c <- counts()
        normalized(c)
    export define eligible() : Real[Fin 6] !{} =
        responses()

# Eq. 6: (1 - p) / C_j within the cluster of j, excluding j, and
# p / (n - C_j - 1) outside it.
module Clusters : Network
    export define columns() : Real[Fin 6, Fin 6] !{} =
        let p = 0.25
        let cluster = [0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
        let same = for i : Fin 6, j : Fin 6. select(i != j && cluster[i] == cluster[j], 1.0, 0.0)
        let size = sum(same, axis=0)
        return for i : Fin 6, j : Fin 6. select(i == j, 0.0, select(same[i, j] > 0.0, (1.0 - p) / size[j], p / (6.0 - size[j] - 1.0)))
    export define eligible() : Real[Fin 6] !{} =
        return for k : Fin 6. 1.0

# Eq. 4: with probability rho the step restarts and draws from the column of
# the cue, and otherwise it draws from the column of the current node.
define kernel(module N : Network, rho : Real) : Real[Fin 6, Fin 6] !{} =
    let m <- N.columns()
    return for to : Fin 6, from : Fin 6. (1.0 - rho) * m[to, from] + rho * m[to, 0]

# The walk as a weighted relation that reads one tick per step and writes
# what the step emits. Its state is the current node and, for each node,
# whether a first hit has already named it. A step to an eligible node not
# yet named writes the node; a step to an ineligible or already named node
# writes none. Output symbol k names node k.
object Tick : {tick}
object Heard : {n0, n1, n2, n3, n4, n5, none}

relation walk [algebra=markov]
    input Tick
    output Heard
    state at[v : 0..6, b0 : 0..2, b1 : 0..2, b2 : 0..2, b3 : 0..2, b4 : 0..2, b5 : 0..2]
    initial at[0, 0, 0, 0, 0, 0, 0] [weight=1.0]
    for v in 0..6, b0 in 0..2, b1 in 0..2, b2 in 0..2, b3 in 0..2, b4 in 0..2, b5 in 0..2
        final at[v, b0, b1, b2, b3, b4, b5] [weight=1.0]
    for u in 0..6, v in 0..6, b1 in 0..2, b2 in 0..2, b3 in 0..2, b4 in 0..2, b5 in 0..2 when u == 0
        arc at[v, 0, b1, b2, b3, b4, b5] -> at[u, 1, b1, b2, b3, b4, b5] [labels=(tick, u), weight=hit[u, v]]
        arc at[v, 0, b1, b2, b3, b4, b5] -> at[u, 0, b1, b2, b3, b4, b5] [labels=(tick, none), weight=miss[u, v]]
        arc at[v, 1, b1, b2, b3, b4, b5] -> at[u, 1, b1, b2, b3, b4, b5] [labels=(tick, none), weight=move[u, v]]
    for u in 0..6, v in 0..6, b0 in 0..2, b2 in 0..2, b3 in 0..2, b4 in 0..2, b5 in 0..2 when u == 1
        arc at[v, b0, 0, b2, b3, b4, b5] -> at[u, b0, 1, b2, b3, b4, b5] [labels=(tick, u), weight=hit[u, v]]
        arc at[v, b0, 0, b2, b3, b4, b5] -> at[u, b0, 0, b2, b3, b4, b5] [labels=(tick, none), weight=miss[u, v]]
        arc at[v, b0, 1, b2, b3, b4, b5] -> at[u, b0, 1, b2, b3, b4, b5] [labels=(tick, none), weight=move[u, v]]
    for u in 0..6, v in 0..6, b0 in 0..2, b1 in 0..2, b3 in 0..2, b4 in 0..2, b5 in 0..2 when u == 2
        arc at[v, b0, b1, 0, b3, b4, b5] -> at[u, b0, b1, 1, b3, b4, b5] [labels=(tick, u), weight=hit[u, v]]
        arc at[v, b0, b1, 0, b3, b4, b5] -> at[u, b0, b1, 0, b3, b4, b5] [labels=(tick, none), weight=miss[u, v]]
        arc at[v, b0, b1, 1, b3, b4, b5] -> at[u, b0, b1, 1, b3, b4, b5] [labels=(tick, none), weight=move[u, v]]
    for u in 0..6, v in 0..6, b0 in 0..2, b1 in 0..2, b2 in 0..2, b4 in 0..2, b5 in 0..2 when u == 3
        arc at[v, b0, b1, b2, 0, b4, b5] -> at[u, b0, b1, b2, 1, b4, b5] [labels=(tick, u), weight=hit[u, v]]
        arc at[v, b0, b1, b2, 0, b4, b5] -> at[u, b0, b1, b2, 0, b4, b5] [labels=(tick, none), weight=miss[u, v]]
        arc at[v, b0, b1, b2, 1, b4, b5] -> at[u, b0, b1, b2, 1, b4, b5] [labels=(tick, none), weight=move[u, v]]
    for u in 0..6, v in 0..6, b0 in 0..2, b1 in 0..2, b2 in 0..2, b3 in 0..2, b5 in 0..2 when u == 4
        arc at[v, b0, b1, b2, b3, 0, b5] -> at[u, b0, b1, b2, b3, 1, b5] [labels=(tick, u), weight=hit[u, v]]
        arc at[v, b0, b1, b2, b3, 0, b5] -> at[u, b0, b1, b2, b3, 0, b5] [labels=(tick, none), weight=miss[u, v]]
        arc at[v, b0, b1, b2, b3, 1, b5] -> at[u, b0, b1, b2, b3, 1, b5] [labels=(tick, none), weight=move[u, v]]
    for u in 0..6, v in 0..6, b0 in 0..2, b1 in 0..2, b2 in 0..2, b3 in 0..2, b4 in 0..2 when u == 5
        arc at[v, b0, b1, b2, b3, b4, 0] -> at[u, b0, b1, b2, b3, b4, 1] [labels=(tick, u), weight=hit[u, v]]
        arc at[v, b0, b1, b2, b3, b4, 0] -> at[u, b0, b1, b2, b3, b4, 0] [labels=(tick, none), weight=miss[u, v]]
        arc at[v, b0, b1, b2, b3, b4, 1] -> at[u, b0, b1, b2, b3, b4, 1] [labels=(tick, none), weight=move[u, v]]

define walk_weights(module N : Network, rho : Real) : walk.Weights !{} =
    let k <- kernel(N, rho)
    let eligible <- N.eligible()
    let hits = for u : Fin 6, v : Fin 6. k[u, v] * eligible[u]
    let misses = for u : Fin 6, v : Fin 6. k[u, v] * (1.0 - eligible[u])
    return {hit = hits, miss = misses, move = k}

# The mass of a record of five steps, written as the symbols the steps emit.
define record_mass(module N : Network, rho : Real, heard : String) : Real !{} =
    let lim <- S.limits()
    let w <- walk_weights(N, rho)
    walk.weight(walk.tape0("tickticktickticktick"), walk.tape1_split(heard), w, lim)

define total_mass(module N : Network, rho : Real) : Real !{} =
    let lim <- S.limits()
    let w <- walk_weights(N, rho)
    walk.weight(walk.tape0("tickticktickticktick"), walk.any1, w, lim)

define network_masses(module N : Network, rho : Real) : Real[Fin 6] !{} =
    let m0 <- record_mass(N, rho, "n1 n2 none n3 n4")
    let m1 <- record_mass(N, rho, "n1 none none n2 none")
    let m2 <- record_mass(N, rho, "n3 n4 none n1 n2")
    let m3 <- record_mass(N, rho, "none n1 n2 none none")
    let m4 <- record_mass(N, rho, "n2 n1 none none none")
    let m5 <- record_mass(N, rho, "none none none none none")
    return [m0, m1, m2, m3, m4, m5]

define cluster_masses() : Real[Fin 6] !{} =
    let m0 <- record_mass(Clusters, 0.0, "n1 n0 none n2 n3")
    let m1 <- record_mass(Clusters, 0.0, "n2 n3 n4 n5 n0")
    let m2 <- record_mass(Clusters, 0.0, "n2 n3 none n4 none")
    let m3 <- record_mass(Clusters, 0.0, "n3 none n1 n0 n2")
    let m4 <- record_mass(Clusters, 0.0, "n1 n2 n3 n4 n5")
    let m5 <- record_mass(Clusters, 0.0, "n2 n0 n1 n3 n4")
    return [m0, m1, m2, m3, m4, m5]

property "each walk's records have total mass one" [numbers=float64] forall (rho : Real in [0.0, 0.2]) =
    expect total_mass(Uniform, rho) == 1.0 within 1e-12
    expect total_mass(Weighted, rho) == 1.0 within 1e-12
    expect total_mass(Clusters, rho) == 1.0 within 1e-12

# The values that enumeration of every path in exact rationals gives in
# checks/test_semantic_references.py, which checks them here.
test "record masses of the four network walks against path enumeration" [numbers=float64] =
    expect network_masses(Uniform, 0.0) == [0.0023148148148148147, 0.03009259259259259, 0.009259259259259259, 0.02546296296296296, 0.07175925925925926, 0.001736111111111111] within 1e-12
    expect network_masses(Uniform, 0.2) == [0.002128703703703704, 0.025944675925925927, 0.006016666666666667, 0.021288136574074076, 0.06097922453703704, 0.001690451388888889] within 1e-12
    expect network_masses(Weighted, 0.0) == [0.003498542274052478, 0.05347771761765931, 0.008707482993197279, 0.0317201166180758, 0.16373177842565598, 0.00011661807580174928] within 1e-12
    expect network_masses(Weighted, 0.2) == [0.004059108704706373, 0.047634552269887546, 0.006552149937526031, 0.0275835697030999, 0.1436587250550366, 0.0001131147736062355] within 1e-12

test "record masses of the cluster-only walk against path enumeration" [numbers=float64] =
    expect cluster_masses() == [0.006591796875, 0.0001220703125, 0.00048828125, 0.0, 0.000732421875, 9.1552734375e-05] within 1e-12
```

The record counts steps and gives no elapsed time. The paper's simulation compares the latent steps of the walk with the patterns of human inter-response times only after normalization ([Abbott et al., 2015, Eqs. 2–4 and 6](https://doi.org/10.1037/a0038693)).

This translation uses one mechanism across graph weights, restart conditions, and response sets. The paper's walk on a graph and its walk on a similarity space have different weight matrices. Each of the four walks produces the basic behavioral signatures of patch departure, though Abbott et al. caution that the mimicry may not be complete, which leaves room for competing search policies. A request for a hint that depends on the progress of the search would change the experiment, and equality in that experiment would require the same laws for acquiring and using hints ([Abbott et al., 2015, Figs. 1–5 and Discussion](https://doi.org/10.1037/a0038693)).

## References

- Abbott, J. T., Austerweil, J. L., & Griffiths, T. L. (2015). Random walks on semantic networks can resemble optimal foraging. *Psychological Review*, 122(3), 558–569. [doi:10.1037/a0038693](https://doi.org/10.1037/a0038693)

