---
title: "Semantic and associative memory"
---

MINERVA 2 and random walks on semantic networks are covered only for the restrictions that the table below states. The tests of MINERVA 2 concern the echo, in the [`traces` module](../traces.qvr.md), and one recognition fixture, in the workspace's [experiments example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/experiments.qvr.md), and the walks are tested in the [semantic memory example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/semantic.qvr.md) for the finite walks that its row states. The last row, for the spreading-activation theory of [Collins and Loftus (1975)](https://doi.org/10.1037/0033-295X.82.6.407), states a constraint and has no test.

## Model coverage

The last column uses the terms that [Model coverage](../coverage.qvr.md) defines.

| Source and specification | State, parameters, and experiment | Observation preserved, and what is left out | Status |
|---|---|---|---|
| [Hintzman 1984](https://doi.org/10.3758/BF03202365), MINERVA 2, Eqs. 1–4 and pp. 97–100 | Ternary occurrence vectors, a realized store shared across probes, the original similarity denominator, and fixed criteria. The two-feature fixture retains each coordinate independently. | Echo intensity and content, content from a partial cue, and the joint response masses for old/old and mixed probes in the checked study. Learning to criterion, iterative probes, and intervention on the compressed state remain open. | QVR fixtures, and an algebraic factorization into support blocks |
| [Abbott et al. 2015](https://doi.org/10.1037/a0038693), four graph walks, Eqs. 2–4, and cluster-only walk, Eq. 6 | A fixed finite directed weight graph, the current vertex, the eligible response set, the visited eligible vertices, and the walk index with the previous first-hit index. The reset option samples the outgoing column of the cue on that step. The walk horizon and the initial vertex are matched. | The joint law of first-visit response order, intervening step counts, and exhaustion of the walk horizon. Training or estimating the graph, a physical law of response time, and strategic patch-leaving are separate commitments. | QVR, in the [example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/semantic.qvr.md). The tested restriction holds without approximation for the stated finite walks |
| [Collins and Loftus 1975](https://doi.org/10.1037/0033-295X.82.6.407), Assumptions 1–13 and Table 1 | Directed typed links among concepts, a distinct lexical network, source-specific activation, and a timed schedule of primes. The evaluator distinguishes signed types of evidence. | An additive propagation rule gives one possible implementation, conditional on chosen link, decay, and arrival functions. Source labels and typed paths must survive until evaluation. The paper leaves the laws of choice and latency underspecified. | Constraint. Linear propagation is one restricted realization. |

## Primary model audit

The derivation for MINERVA 2 is given in the [`traces` module](../traces.qvr.md#minerva-2), and the derivation for the walks accompanies their tests in the [semantic memory example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/semantic.qvr.md). The following subsection concerns the last row.

### Spreading activation

The extended spreading-activation theory of [Collins and Loftus (1975)](https://doi.org/10.1037/0033-295X.82.6.407) treats activation as specific to its source. Activation spreads across typed conceptual and lexical links, attenuates with the accessibility of a link and with time or intervening activity, and triggers evaluation when contributions from different sources reach threshold at an intersection.

A finite synchronous specialization retains one vector $x_s$ for each origin $s$. If the scalar persistence $d$ and the weighted propagation $W$ are fixed and additive, then the next vector is $x'_s=d x_s+W x_s+u_s$, where $u_s$ is the external drive at the source, and the matrix product is a `read`. Given path evidence specific to each source with matched arrival times, signed evidence can also be summed up to the first decision boundary.

Reducing the trace to a single activation for each node loses the provenance needed to reconstruct paths. In particular, rejection on discovering a mutually exclusive subordinate, which the article treats as strong negative evidence, and rejection slowed by matching properties may require different paths at similar levels of activation. Neither the article's account of priming nor the network search that it extends fixes the quantitative weights, a stochastic clock, or a distribution of response times. The linear propagation above is thus one restricted realization of a theory that constrains models without specifying one ([Collins and Loftus, 1975, Assumptions 1–13, Table 1, and p. 423](https://doi.org/10.1037/0033-295X.82.6.407)).
