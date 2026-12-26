# Cognitive interface

Understanding a sentence or a scene draws on several cognitive systems at once, such as a parser, a memory, and the visual system, and models of each are usually developed separately. To combine two such models, or to relate one to an experiment, each must state when information becomes available to it, so that its output at a time cannot depend on what happens later. `cognitive_interface` provides [QVR](https://quivers.dev/reference/qvr/) definitions for stating this and for running timed models in tasks that respond to them. It makes no assumptions about what a model represents.

The package is a [literate program](https://quivers.dev/reference/qvr/literate-modules/). Each module states its definitions mathematically beside the code, and the package example contains the tests that `qvr test` checks.

## Getting started

The package requires Quivers 0.99 or later with its `layers` extra, on Python 3.14 or later, and uses `clocks` from [Time Series](https://github.com/quivers-dev/timeseries).

The workspace has no release, and so the package is used by path: in a checkout of this workspace, set the `cognitive_interface` dependency of your project to the path of this package and run `qvr lock`. The first command below installs Quivers. The second adds the package by its registry name from the directory that contains your project's `qvr.toml`, and it applies once the workspace has a published release.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add @aaronstevenwhite.io/cognitive_interface
```

Then import `cognitive_interface` in a QVR module. The [worked example](src/cognitive_interface/examples/active_perception.qvr.md) is a checked module that reads late reports, integrates a signal, and runs a viewer through a task.

## Interface

The principal abstractions are an event with two times (when it occurred and when it became available), a process that is evaluated on the part of a history available at a time, and a timed model, which is a program whose weight is the probability of a record of its responses to a list of timed inputs. A timed model is a model with continuous or timed states in the sense of [`interaction`](../interaction/README.md), which computes the probabilities of a model's interaction with a task. The package that uses these definitions chooses the type of times and the clock, the representation of a history, and the types of inputs and records.

Every exported operation is pure. The only failure is that of a timed run, which returns the problem `InvalidClock` for an input that becomes available before the previous input or before it occurs. The following table links the public modules and lists what each exports.

| Module | Main definitions | What they do |
|---|---|---|
| [`cognitive_interface`](src/cognitive_interface.qvr.md) | `Clock`, `Order`, `Payload`, `Event`, `HistoryCut`, `EventPrefix`, `Observe` | clocks and the order law that their times must satisfy, events with the times at which they occurred and became available, and a model evaluated on the information available at a time, $F(t, h\vert_t)$ |
| [`cognitive_interface.finite`](src/cognitive_interface/finite.qvr.md) | `ClockProblem`, `InvalidClock`, `Admitted`, `TimedModel`, `Timed` | the check of timed inputs against a clock, and the probability of a record of a timed model once its inputs are admitted |
| [`cognitive_interface.composition`](src/cognitive_interface/composition.qvr.md) | None | the conditions under which models can be combined and one model can replace another |
| [`cognitive_interface.adapters`](src/cognitive_interface/adapters.qvr.md) | None | what an adapter must state to connect a grammar, a semantic theory, or a parser to this interface |

A model can define a history of events, samples, or continuous signals. `HistoryCut` states the equation that restricting a history more than once must satisfy, and `Observe` uses an instance's restriction to evaluate a process over each representation. Quivers checks the equation exhaustively for an instance with finite, enumerable carriers and tests it at generated values otherwise. A clock must order its times as a total preorder, and `Order` counts the failures of that law at three times. The finite module handles models whose inputs are timed events, where a timed model is a program and the probability of a record is the weight of that program.

Two modules are conceptual. [Composing cognitive models](src/cognitive_interface/composition.qvr.md) states what a model must specify to be combined with others, and when one model can replace another. [Connecting a model](src/cognitive_interface/adapters.qvr.md) discusses how a grammar, a semantic theory, or a parser can be related to this interface. The [`memory_examples` package](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples.qvr.md) of this workspace combines memory models with tasks. It includes no grammar, parser, or semantic theory, so the discussion of those theories in `cognitive_interface.adapters` describes what an adapter would have to state and is not backed by a checked example in this workspace.

## Examples

- [An example of active perception](src/cognitive_interface/examples/active_perception.qvr.md) reads reports that arrive late, integrates a continuous signal, and models a viewer whose eye movements determine when the next picture is seen. The sum of the available reports is 1 at time 1 and 11 at time 2, and the viewer's expected report of elapsed time is $5/4$.

## Checks

From this directory, the following commands resolve the dependencies, build the package, and run every `test` in the literate modules.

```sh
qvr lock
qvr build --offline
qvr test --no-cache src
```

All of the package's tests are in the example. The tests of the reports, the signal, and the clock compare values with `exactly`, and the tests of the viewer compare probabilities in double precision to within $10^{-15}$. They establish the stated values for the listed cases: (i) the reports available at two times and the integral of a signal at two times; (ii) the nesting equation of `HistoryCut` on one pair of cuts for each of two instances and, in two properties, at every pair of five times, together with the order law for real time and its failures for a strict and a cyclic relation; (iii) the total probability and the expected report of the viewer, the effect of the next picture's availability, and the records that end before the next picture; (iv) probability zero for a record that does not fit its inputs and for inputs of the wrong kind; and (v) a clock rejected under each of its two conditions, with two admitted controls. At the workspace root, `qvr ci source --member cognitive_interface` stages the dependencies and runs the same checks.

## Versions

The manifest gives the version of the package, and the package requires Quivers 0.99 or later with its `layers` extra, on Python 3.14 or later, and depends on `clocks` 0.1.0. The workspace's checks run Quivers 0.99.0 on Python 3.14. The registry name is `@aaronstevenwhite.io/cognitive_interface`. The [changelog](CHANGELOG.md) lists the changes to the package.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
