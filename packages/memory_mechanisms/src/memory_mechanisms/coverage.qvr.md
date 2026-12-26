---
title: "Model coverage"
---

A claim that the package covers a published model is checkable only for a stated variant, experiment, and observation. The coverage tables state these, in nine tables on the domain pages listed [below](#primary-model-audit). Each row concerns one variant of a published model in one experiment. It gives the source, the state and parameters that a translation into the operations of `memory_mechanisms` needs, and the observation whose probability the translation preserves, together with what the translation leaves out. The [model audit](#primary-model-audit) gives the derivations, and the [package README](../../README.md#checks) describes the tests.

The last column of each table uses the six terms defined in the following table. They distinguish four cases: a test in QVR; a derivation or a calculation on paper, which the terms Exact, Component, and Approximate grade; a mechanism for which no reduction is known; and an observation for which the study states no model.

| Status | Meaning |
|---|---|
| QVR | The translation is implemented, and a test checks it for the parameters that the test states. |
| Exact | The equality is derived on paper for the stated experiment, with no test of the whole experiment in QVR. |
| Component | The equality holds for an intermediate state or for one step, and the rest of the model can still affect the published observation. |
| Approximate | A finite calculation approximates the stated probabilities, within the error and for the tasks that the row gives. |
| Open | No reduction is known for the mechanism that produces the observation. |
| Constraint | The study reports an observation that a model should explain, without stating a model of it. |

A QVR status is thus a claim about a tested operation or a restricted variant at the parameters of its fixture, and an Exact status is a claim about a documented reduction. No status asserts that a published fit, or the predictions of a full model across experiments, has been reproduced, since the full versions of the named model families have assumptions, parameters, and predictions beyond those in the rows.

## Primary model audit

The audit takes the papers assessed in the [survey](survey.qvr.md) one at a time and asks which of their predictions can be computed exactly with the operations of the package. A translation preserves a prediction if it gives the same distribution over a stated record for the same interventions and corresponding parameters. The choice of record decides what is preserved, since a translation that preserves the probability of the first response may say nothing about what follows a failed attempt.

For each model, the audit states which of three cases holds: (i) the operations of the package compute the published law for a finite experiment; (ii) the package shares a mechanism with the model but lacks some of the other operations of the model; or (iii) the study gives an observation that constrains a model without specifying one. The coverage tables summarize the result for each model, and [Reductions between models](reductions.qvr.md) states the two claims on which the implemented cases rest and links their derivations. Each of the nine domain pages below gives the table for its domain. It links to the module or example in which the derivation of a tested row accompanies its test, and it gives the audit of what has no test. The citations on the coverage pages link the sources directly, and their full references are in the [reference list](../memory_mechanisms.qvr.md#package-references) of the root module.

- [Short-term and working memory](coverage/short_term_memory.qvr.md)
- [Episodic and contextual memory](coverage/episodic_memory.qvr.md)
- [Semantic and associative memory](coverage/semantic_memory.qvr.md)
- [Recognition](coverage/recognition.qvr.md)
- [Free recall, cued recall, and serial order](coverage/recall.qvr.md)
- [Retrieval and forgetting](coverage/forgetting.qvr.md)
- [Consolidation and neural mechanisms](coverage/consolidation.qvr.md)
- [Procedural and motor memory](coverage/motor_memory.qvr.md)
- [Prospective memory](coverage/prospective_memory.qvr.md)
