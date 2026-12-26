# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- Define sums of traces weighted by their match to a cue, associative stores with the law of superposition, and binary Hopfield networks, in `memory_mechanisms.association`, and the MINERVA 2 echo and feature masking in `memory_mechanisms.traces`.
- Define the drift of temporal context, for one input and as a scan over a list of inputs, in `memory_mechanisms.context`, and binding, cued activation, and the decision model of direct retrieval in an interference model of working memory, in `memory_mechanisms.interference`.
- Define motor adaptation with several rates of learning, with parallel and cascade realizations, for one trial and as a scan over a schedule, in `memory_mechanisms.motor`.
- Define response rules in `memory_mechanisms.choice`: ratings from a vector of criteria, their law under normal evidence, and the point law of a rating that the evidence fixes, the ratio and Gumbel rules for choosing among alternatives, and retrieval against a noisy threshold.
- Define retention curves, two-store systems, the strength of a history of uses, and base-level activation in `memory_mechanisms.forgetting`, and the entry and displacement laws of a rehearsal buffer in `memory_mechanisms.rehearsal`.
- Observe or sample the place vacated on entry into a full buffer with `Uniform.Displaced` or `Ranked.Displaced` in `memory_mechanisms.rehearsal`.
- Define recognition models over confidence criteria, with dual-process, REM, and MINERVA 2 instances and their ROC points, in `memory_mechanisms.recognition`.
- Document reductions between models, fixed-size summaries for retrieval, the coverage of published models in nine domains, and the survey behind it, in the modules `memory_mechanisms.reductions`, `memory_mechanisms.summaries`, `memory_mechanisms.coverage`, and `memory_mechanisms.survey`.
- Add the example `fact_recall`.
