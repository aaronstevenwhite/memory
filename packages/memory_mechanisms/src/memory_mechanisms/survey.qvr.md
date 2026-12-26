---
title: "Literature survey across nine memory domains"
---

The survey asks which published models of human memory can be expressed with the operations of `memory_mechanisms`, and which of their predictions are preserved when they are. This page describes how we selected the models and what remains to be assessed. The coverage tables, which [Model coverage](coverage.qvr.md) links, give the result for each assessed model, the [model audit](coverage.qvr.md#primary-model-audit) gives the derivations, and the [references](../memory_mechanisms.qvr.md#package-references) give the primary sources.

Predictions about which item is retrieved, or about the order of responses, are often preserved, provided that the translation retains the history and the clock that the source model uses. Predictions that depend on how evidence accumulates, on how representations are learned and reconstructed, or on when a participant decides to check for a cue usually need mechanisms that the package does not provide.

## Search

This is a scoping survey whose inclusion criteria apply at the level of models. We ran 86 queries on 16 December 2026, which returned 770 ranked results and 599 distinct URLs. These counts concern results and URLs and do not count studies, since one study can appear as a PDF, an abstract, a repository record, and a publisher's page.

The search had two passes. The first searched for (i) known models and their lineages; (ii) terms for tasks and mechanisms, to find more recent primary work; and (iii) formal reviews, empirical contrasts, and primary sources across domains. The second searched each domain by full titles, names of variants, authors' publication lists, repositories, and supplementary materials, and it followed the citations of work on retrieved context, semantic search, serial order, and event memory to resolve particular contrasts. We did not export results from subscription databases or follow every forward citation.

## Inclusion

A primary paper entered the audit if it specifies a mechanism and a way to measure it, or if it isolates an identifiable part of such a mechanism. A paper with only verbal commitments or task contrasts could contribute an empirical constraint, and reviews served to find primary papers. We excluded applications without a formal claim about memory, duplicate versions of a paper, retrieval systems from engineering, and papers on related language tasks without a separate memory mechanism.

Among the remaining papers, we gave priority to landmarks with distinct assumptions about state or control and to recent work that changed a mechanism or an observable. We read each assessed paper in full, including the appendices and the supporting information on which the assessment relies.

## Counts

Screening identified 68 candidate papers across nine domains, of which we read 34 in full. Of those 34, 25 have a reduction that is implemented in QVR and checked on a finite case, 5 have a translation of a law or of a component that is derived on paper, 1 has an operative mechanism without a reduction, and 3 give empirical constraints. Of the remaining 34, we obtained the full text of 13 without assessing it, and 21 were identified from citations or indexes without being obtained. Some of the latter describe a research program or a task and not a single model.

The following table reports these counts by domain. Its row sums give the candidates of each domain, and every domain has at least one implemented reduction.

| Domain | Candidates | Implemented | Analytic | Constraint | No reduction | Obtained, not assessed | Identified only |
|---|---|---|---|---|---|---|---|
| Short-term and working memory | 11 | 4 | 0 | 1 | 0 | 2 | 4 |
| Episodic and contextual memory | 9 | 2 | 2 | 0 | 0 | 3 | 2 |
| Semantic and associative memory | 8 | 2 | 0 | 1 | 0 | 3 | 2 |
| Recognition | 8 | 2 | 0 | 0 | 0 | 3 | 3 |
| Free recall, cued recall, and serial order | 8 | 1 | 1 | 0 | 0 | 1 | 5 |
| Retrieval and forgetting | 7 | 3 | 1 | 0 | 0 | 1 | 2 |
| Consolidation and neural mechanisms | 6 | 3 | 1 | 0 | 0 | 0 | 2 |
| Procedural and motor memory | 5 | 3 | 0 | 0 | 1 | 0 | 1 |
| Prospective memory | 6 | 5 | 0 | 1 | 0 | 0 | 0 |
| Total | 68 | 25 | 5 | 3 | 1 | 13 | 21 |

The four columns for assessed papers correspond to the status terms of [Model coverage](coverage.qvr.md), though the correspondence is many-to-one. A coverage table classifies rows, and a paper can have several rows, on more than one domain page, some with two terms. The survey counts each paper once, in one domain, by the best status among its rows under the precedence QVR, Exact, Approximate, Component, Open, and Constraint. A paper with a QVR row, alone or with a second term, is counted as Implemented, and a paper whose best status is Exact, Approximate, or Component is counted as Analytic. A paper whose best status is Open is counted under No reduction, and a paper whose best status is Constraint under Constraint. The papers of the last two columns have no rows.

## Assessed mechanisms and open comparisons

The next table lists, for each domain, the mechanisms whose full text we assessed and the comparison that remains open. It names each mechanism under the domain in which the counts place its paper. Three papers also have rows on a second coverage page: the recall page has rows for the single-probe and LTS free-recall variants of [Atkinson and Shiffrin (1968)](https://doi.org/10.1016/S0079-7421%2808%2960422-3) and for the retrieval competition of CMR, and the recognition page has a row for the old/new readout of MINERVA 2. The last column says which intervention or observable the open comparison turns on, and so what a further reduction in that domain would have to represent.

| Domain | Full-text evidence considered | Outstanding contrast and its effect on coverage |
|---|---|---|
| Short-term and working memory | The continuous paired-associate models of [Atkinson and Shiffrin (1968)](https://doi.org/10.1016/S0079-7421%2808%2960422-3), the original multicomponent proposal, interference under fixed cues, fixed-resolution storage, and variable-precision sensory encoding | Time-based resource sharing and serial-order-in-a-box for complex span were not assessed. The executive schedule, forgetting during distractors, and removal from working memory require different interventions than a fixed probe. |
| Episodic and contextual memory | Original TCM, original CMR study and source reinstatement, continuous-memory CMR2 with outcome editing, and the power-rule TCM-DR variant with discrete convergence detection | Emotional CMR3 and latent event inference were not assessed. Initial context, boundary events, and feedback from covert and overt retrievals change later recall. Repeated trials and joint latency and recall can adjudicate competing variants. |
| Semantic and associative memory | Source-specific spreading activation, MINERVA 2 echo, and graph walks with reset or cluster-only comparisons | LSA, BEAGLE, and the recent extended Markov-network account were obtained but not assessed. Learned graphs, spatial similarity, and search policy can all affect clustering. Fixed-graph equality leaves acquisition and strategic patch switching open. |
| Recognition | The early dual-process confidence and inclusion/exclusion model and the odds over images in REM, with the storage and activation rules of each variant | The context-noise BCDMEM and the diffusion and confidence timing accounts were obtained but not assessed. Matching old/new proportions or confidence bins leaves accumulation and latency open. |
| Free recall, cued recall, and serial order | SAMS free and part-list cuing and the Start–End Model's positional recall and error classes | Absolute-position models, ordinal primacy gradients, and chaining accounts were not assessed. Cuing, list-length changes, grouping, repeated items, and cross-trial intrusions can expose different assumptions even when serial-position curves agree. |
| Retrieval and forgetting | History-dependent power traces, two-timescale fact recall, SIMPLE temporal distinctiveness, and savings and retention curves in the Ebbinghaus replication | The fuller ACT-R architecture, spaced-practice variants, and an item-level mechanism for savings remain open. Matching the initial and delayed learning criteria would distinguish savings from single-probe retention. |
| Consolidation and neural mechanisms | Binary pattern completion, synaptic cascades, two-compartment Complementary Learning Systems, and a modern Hopfield teacher with a generative student | Full interleaved network training, competing long-term hippocampal-dependence accounts, and alternative synaptic dynamics remain open. Pattern completion, synaptic retention, and learned reconstruction require different state. |
| Procedural and motor memory | Single- and multirate motor adaptation, Contextual Inference (COIN), instance theory of automatization, and ACT-R 5 production compilation | The assessment covers the COIN fixed-parameter filter and channel predictions. The full learner assigns credit under uncertainty and creates new contexts as parameters change. Those commitments remain open alongside action-specific rule learning. |
| Prospective memory | Three- and four-response event-based trees, two later tree applications, Delay Theory, Prospective Memory Decision Control (PMDC), and a time-based versus event-based monitoring experiment | The two decision models yield restricted binned latency laws. The spontaneous initiation of intention retrieval and interventions on cue timing or the availability of clock information require additional state and a check policy. |

## Versions and supplements

The assessments use the published version of each article with its appendices. For CMR2, the audit uses the parameters as corrected in the erratum that the authors posted on their laboratory sites ([Lohnas et al., 2015](https://doi.org/10.1037/a0039036); [erratum](https://computationcognitionmemory.syracuse.edu/wp-content/uploads/2022/07/LPK15e.pdf)). For Delay Theory, the assessment uses the article and its appendix and leaves aside the separate supplement, which reports subsidiary results ([Heathcote et al., 2015](https://doi.org/10.1037/a0038952)).

## Disagreements among models

Some models that appear to disagree explain different measurements. In the part-list variant of the Search of Associative Memory, the first recovery of a provided item counts as a success for the search without counting toward critical recall, which affects when the search stops ([Raaijmakers and Shiffrin, 1981](https://doi.org/10.1037/0033-295X.88.2.93)). That explanation concerns a different manipulation from cuing a position in serial recall, and so the two cannot be compared directly.

In other cases, one measurement fits several mechanisms. A random walk over a full semantic network can reproduce the reported statistics of clusters in fluency tasks under some representations of the network, but the same statistics are also compatible with a strategic search. Joint measurements can separate such accounts. For instance, a race between accumulators predicts a relation between latency and response that a mixture of categorical responses does not.

The package does not represent semantic change through replay, decisions about when to check a clock, or the acquisition of production rules.
