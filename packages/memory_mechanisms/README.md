# Memory mechanisms

Theories of human memory make claims about what is stored, how it is retrieved, and how it changes, but an experiment records only responses. Two theories that store different things can thus predict the same responses in one experiment and different responses in another. `memory_mechanisms` provides [QVR](https://quivers.dev/reference/qvr/) programs for operations that many such theories share, such as the sum of stored traces weighted by their match to a cue, so that theories built from those operations can be compared on the same predictions.

The package is a [literate program](https://quivers.dev/reference/qvr/literate-modules/). Each module states its definitions mathematically, gives the source of each, and includes examples that `qvr test` checks.

Most of the published models discussed below are covered only in part. A test in a module supports a claim about one operation at the parameters of that test, and a derivation in the literate pages supports a claim about one stated experiment under stated restrictions. Neither reproduces a published fit, and the [coverage tables](src/memory_mechanisms/coverage.qvr.md) say which kind of support each model has.

## Getting started

The package requires Quivers 0.99 or later with its `layers` extra, on Python 3.14 or later. The first command below installs Quivers. The second adds the package by its registry name from the directory that contains the `qvr.toml` of your project, and it applies once the workspace has a published release.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add @aaronstevenwhite.io/memory_mechanisms
```

The workspace has no release, and so the package is used by path: in a checkout of the workspace, set the `memory_mechanisms` dependency of a local project to the path of this package before running `qvr lock`, and then import `memory_mechanisms` in a QVR module. The package uses `chronometry` and `observation` from [Time Series](https://github.com/quivers-dev/timeseries). The [worked example](src/memory_mechanisms/examples/fact_recall.qvr.md) contains a runnable QVR test.

To compute the probability of a whole experimental record, combine the package with [`interaction`](../interaction/README.md), which runs a model through a task that can respond to it.

## Interface

The package exports three kinds of definition: (i) computations over tensors and lists, none of which has an effect; (ii) signatures with their instances, such as the choice rules and the retention curves; and (iii) programs that observe a response, whose weight is the probability of that response. Each takes its parameters (gains, decay rates, criteria, thresholds) as arguments, so a client chooses every parameter value and every stored pattern. The table below links each public module and states its role.

| Module | Role |
| --- | --- |
| [`memory_mechanisms`](src/memory_mechanisms.qvr.md) | The root module, which re-exports `memory_mechanisms.association` and lists the works that the package cites. |
| [`memory_mechanisms.association`](src/memory_mechanisms/association.qvr.md) | Cue-weighted sums over stored traces, outer-product association matrices, and the binary Hopfield network for storing and completing patterns. |
| [`memory_mechanisms.choice`](src/memory_mechanisms/choice.qvr.md) | Response rules: confidence ratings from ordered criteria, their law under normal evidence, and the point law of a rating that the evidence fixes, the ratio and Gumbel rules for choosing among alternatives, and the logistic retrieval probability of ACT-R given activation and threshold. |
| [`memory_mechanisms.context`](src/memory_mechanisms/context.qvr.md) | Drift of a unit-length context vector, as in the temporal context model, each time an item is studied or recalled. |
| [`memory_mechanisms.traces`](src/memory_mechanisms/traces.qvr.md) | Multiple-trace computations: the MINERVA 2 echo for familiarity and cued recall, and feature masking. |
| [`memory_mechanisms.forgetting`](src/memory_mechanisms/forgetting.qvr.md) | Retention curves, two-store systems, the strength of a history of uses, and base-level activation in ACT-R. |
| [`memory_mechanisms.rehearsal`](src/memory_mechanisms/rehearsal.qvr.md) | Displacement rules of a rehearsal buffer and the residence of an item in it. |
| [`memory_mechanisms.recognition`](src/memory_mechanisms/recognition.qvr.md) | Recognition models over k confidence criteria, their ROC points, and REM and MINERVA 2 recognition. |
| [`memory_mechanisms.motor`](src/memory_mechanisms/motor.qvr.md) | Multirate state-space updates for motor adaptation, in which each process retains part of its state and learns from trial error. |
| [`memory_mechanisms.interference`](src/memory_mechanisms/interference.qvr.md) | Item-context bindings, cued activations, and the decision model of direct retrieval in an interference model of working memory, under a response rule of `memory_mechanisms.choice`. |
| [`memory_mechanisms.reductions`](src/memory_mechanisms/reductions.qvr.md) | Two conditions under which a translation of one model of memory into another preserves the probability of every record, argued on paper, with links to their application to the models that the package implements. |
| [`memory_mechanisms.summaries`](src/memory_mechanisms/summaries.qvr.md) | Summaries of fixed size that preserve the predictions of three retrieval models, including retrieval during parsing, derived on paper. |
| [`memory_mechanisms.coverage`](src/memory_mechanisms/coverage.qvr.md) | The status terms of the model coverage tables and the method of the primary model audit. |
| [`memory_mechanisms.coverage.short_term_memory`](src/memory_mechanisms/coverage/short_term_memory.qvr.md) | The coverage table and the model audit for short-term and working memory. |
| [`memory_mechanisms.coverage.episodic_memory`](src/memory_mechanisms/coverage/episodic_memory.qvr.md) | The coverage table and the model audit for episodic and contextual memory. |
| [`memory_mechanisms.coverage.semantic_memory`](src/memory_mechanisms/coverage/semantic_memory.qvr.md) | The coverage table and the model audit for semantic and associative memory. |
| [`memory_mechanisms.coverage.recognition`](src/memory_mechanisms/coverage/recognition.qvr.md) | The coverage table and the model audit for recognition. |
| [`memory_mechanisms.coverage.recall`](src/memory_mechanisms/coverage/recall.qvr.md) | The coverage table and the model audit for free recall, cued recall, and serial order. |
| [`memory_mechanisms.coverage.forgetting`](src/memory_mechanisms/coverage/forgetting.qvr.md) | The coverage table and the model audit for retrieval and forgetting. |
| [`memory_mechanisms.coverage.consolidation`](src/memory_mechanisms/coverage/consolidation.qvr.md) | The coverage table and the model audit for consolidation and neural mechanisms. |
| [`memory_mechanisms.coverage.motor_memory`](src/memory_mechanisms/coverage/motor_memory.qvr.md) | The coverage table and the model audit for procedural and motor memory. |
| [`memory_mechanisms.coverage.prospective_memory`](src/memory_mechanisms/coverage/prospective_memory.qvr.md) | The coverage table and the model audit for prospective memory. |
| [`memory_mechanisms.survey`](src/memory_mechanisms/survey.qvr.md) | How the candidate papers were searched for, selected, and counted, and which of them the coverage tables assess. |

A project that needs only one module can import that module by its dotted name, since the root module re-exports `memory_mechanisms.association` alone.

The [root module page](src/memory_mechanisms.qvr.md#modules) lists the main definitions of each module and what they compute.

Each module gives the signature of every definition that it exports, and `qvr doc` followed by a module name prints them. The type checker establishes the shapes in each signature. The conditions on values (unit length, positive ages, positive scales) are the caller's to meet, and the defining module states them. The [package references](src/memory_mechanisms.qvr.md#package-references) list the published sources of the models.

## Examples

- [Recall across sessions](src/memory_mechanisms/examples/fact_recall.qvr.md) computes the probability that a fact is recalled at the first test of a second session when the time between sessions is rescaled. It combines the base-level activation of `memory_mechanisms.forgetting` with the Gumbel rule of `memory_mechanisms.choice` between retrieval and a threshold. With effective ages 4 and 6, unit decay and noise, and a threshold of zero, the expected probability is $5/17$, and a very long interval with a large decay gives a probability of zero to within $10^{-14}$.

## Checks

At the workspace root, run `qvr ci source --member memory_mechanisms`. This stages the package's dependencies, builds it, and runs the tests of its literate modules and its example. In the package directory, `qvr lock` followed by `qvr test --no-cache src` runs the same tests against the local lockfile.

A passing run establishes that every module type-checks, so that the dimensions of vectors and matrices agree at every call, and that each test's stated value holds, exactly for the rational comparisons and to within the tolerance that each floating-point comparison states. A property checks its law only at the inputs that it lists, and the package contains no proof, and so a passing check supports a reduction only at the tested cases.

Most expected values can be checked by hand from the published equation, and the host checks described below recompute the others. Comparisons of rational values are exact, and the tests that involve matrix products, logarithms, exponentials, or square roots allow an error of $10^{-14}$ or $10^{-15}$. The properties, which compare two computed values on a grid, allow $10^{-12}$, with three wider tolerances that the modules state: $10^{-10}$ against a Runge-Kutta solution, $10^{-9}$ for a rating law of vanishing spread, and $10^{-5}$ for the limit of the rank-weighted displacement rule.

None of the tests fits a model to the responses of participants. Five host checks under `checks/`, which `qvr ci source` runs with `pytest`, derive expected values independently of the modules. `test_reference_values.py` recomputes the expected values of the Gumbel, ratio, rating, `unit`, `drift`, and Hopfield tests from closed forms in 50-digit decimal arithmetic. `test_declared_families.py` compares draws of the sampler of `Ordinal` with its mass. `test_recognition_references.py` recomputes the REM.1, MINERVA 2, and dual-process values of the recognition tests by enumeration and requires that a wrong count of codes is refused, and `test_settle_references.py` does so for the drawn-site Hopfield tests by enumerating the schedules. `test_fact_recall_references.py` recomputes the probabilities of the fact recall example in exact rational arithmetic. The coverage tables, which [Model coverage](src/memory_mechanisms/coverage.qvr.md) links, mark which reductions have a test in QVR and which are derived only on paper.

The pages of the `memory_examples` package also give numerical values for the derivations that it tests, so that they can be compared with an independent implementation: for the rehearsal buffer of Atkinson and Shiffrin, the COIN model, Prospective Memory Decision Control, REM, and SIMPLE.

## Versions

The manifest gives the version of the package, and the package requires Quivers 0.99 or later with its `layers` extra, on Python 3.14 or later. The workspace's `.github/qvr-ci.toml` configures publication under the handle `aaronstevenwhite.io`. The [changelog](CHANGELOG.md) lists the changes to the package.

## License

The package is distributed under the MIT License. The [`LICENSE`](LICENSE) file gives the full text and names the copyright holder, Aaron Steven White. The package includes no separately licensed material.
