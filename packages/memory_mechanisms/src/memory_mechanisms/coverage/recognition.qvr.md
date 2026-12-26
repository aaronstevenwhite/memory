---
title: "Recognition"
---

Three accounts of recognition judgments are covered only for the fixed probes and designs that the table below states. The MINERVA 2 row is tested for fixed probes over a shared store, and the dual-process and REM rows are tested for fixed designs in the workspace's [recognition example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/recognition.qvr.md), which takes their laws from [`memory_mechanisms.recognition`](../recognition.qvr.md).

## Model coverage

The last column uses the terms that [Model coverage](../coverage.qvr.md) defines.

| Source and specification | State, parameters, and experiment | Observation preserved, and what is left out | Status |
|---|---|---|---|
| [Hintzman 1984](https://doi.org/10.3758/BF03202365), intensity and recognition criterion | Realized ternary traces and a criterion map common to the fixed probes. | Recognition probabilities in the shared-store fixture. Conditional similarity evidence can also be read out at ordered criteria. | QVR for joint binary outcomes over fixed probes |
| [Yonelinas 1994](https://doi.org/10.1037/0278-7393.20.6.1341), dual-process receiver-operating characteristic (ROC), pp. 1343–1345 | A given recollection probability, a Gaussian equal-variance familiarity separation, and fixed confidence boundaries. Recollection is independent and is routed by the true list and the instruction to the appropriate extreme. New items have no recollection branch. | The whole finite confidence distribution and the cumulative ROC for inclusion, exclusion, and old/new judgments under the stated routing. The recognition module computes the normal bin integrals. Partial recollection, endogenous criteria, and latency remain open. | QVR, in the [example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/recognition.qvr.md). The tested restriction holds without approximation as a finite readout |
| [Shiffrin and Steyvers 1997](https://doi.org/10.3758/BF03209391), REM.1–5 and Appendix B | Sparse integer features, known comparison values, geometric base rates of features, storage and accuracy parameters, and activation filters and image identity specific to each variant. | The fixed-design law from study to recognition for REM.1, and the single-word odds for REM.2. The readouts of REM.3–5 and Appendix B preserve odds conditional on matching realized representations and thresholds. Random word generation and the full policies for repetition and extralist items remain open. | QVR, in the [example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/recognition.qvr.md). The tested restriction holds without approximation as a fixed-design reduction for REM.1 and a restriction of REM.2; Component elsewhere. The example computes REM.1 odds of Fig. 1. |

## Primary model audit

The derivation for MINERVA 2 is given in the [`traces` module](../traces.qvr.md#minerva-2), and the derivations for the dual-process model and REM accompany their tests in the [recognition example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/recognition.qvr.md).
