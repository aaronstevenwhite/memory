# Interaction

In many experiments the next input depends on the participant's last response, and so the probability of a record depends on a model of the participant and on the task together. `interaction` provides [QVR](https://quivers.dev/reference/qvr/) definitions that describe the two separately and compute the probability of a record exactly, for models with finitely many states, inputs, and responses. For a model with continuous or timed state, the package states the same operation as the weight of a program.

The package is a [literate program](https://quivers.dev/reference/qvr/literate-modules/). Its modules state each definition mathematically beside the code and include examples that `qvr test` checks.

## Getting started

The package supplies the signatures and the join only, and the package that uses it writes the model and the task. It requires Quivers 0.98 or later with the `layers` extra, on Python 3.14 or later, and depends only on the standard library of Quivers.

In a checkout of this workspace, set the `interaction` dependency of your project to the path of this package and run `qvr lock`. To use the registry name instead, run the following commands from the directory that contains your project's `qvr.toml`.

```sh
python -m pip install 'quivers[layers]>=0.98'
qvr add @aaronstevenwhite.io/interaction
```

Then import `interaction` in a QVR module. The [first worked example](src/interaction/examples/weighted_response.qvr.md) is a checked module that builds a law of two branches and reads off the probability of one action.

## Interface

The principal abstraction is `Recorded`, the signature of a model in a task, whose one operation gives the probability of a record. A model with finitely many states, inputs, and responses is a weighted relation from inputs to responses, and a task is a relation from responses to the inputs that it offers next. `Session` is the signature of the two over shared alphabets, and `Run(P)` joins them, so that the probability of a record of responses is summed over the inputs.

A model with continuous state, or one whose inputs arrive at real times, is a program whose weight is the probability of a record. The package that uses these definitions chooses the alphabets, the arcs, and their weights.

A run that is not a law stops with an error. A program refuses a law with a negative or nonfinite weight or a total weight of zero when it runs. A relation refuses an arc weight that is negative or nonfinite, a record with a symbol outside its alphabet, and a record beyond the limits of `std.strings`. The following table links the two public modules and lists what each exports.

| Module | Definitions | What they compute |
|---|---|---|
| [`interaction`](src/interaction.qvr.md) | `Recorded`, `Mass` | the probability of a record of a model in a task, and the total probability of a list of records |
| | `Session`, `Run` | a model with joint weights $K(s', a \mid s, i)$ and its task as two Markov relations, and their join, whose weight is the probability of a record of responses |
| | `Obligation` | the check, from the task alone, that the weight of an offered input does not depend on the response to that input |
| [`interaction.runs`](src/interaction/runs.qvr.md) | `AttemptRate`, `Outcomes`, `Attempts` | the attempts task, in which an item is attempted until it succeeds, as a session over a module that holds the rate of success |
| | `Quarter`, `AttemptRuns` | the rate $1/4$, and the records of the attempts task with their probabilities at that rate |

When the task keeps the obligation of `Session`, the probabilities of the records of one horizon sum to one up to floating-point rounding. The join does not enforce the obligation, and the records of a task that breaks it have probabilities that sum to more than one. The module [`interaction`](src/interaction.qvr.md#operations-on-a-step) also states sequential composition and interruption as programs. The module [`interaction`](src/interaction.qvr.md#references) lists the one published source that the package cites.

- The [examples in experimental tasks](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples.qvr.md) of this workspace use these definitions with models from `memory_mechanisms` in recognition, motor adaptation, and prospective memory.
- `cognitive_interface` adds time to the interaction of a model with a task in its module [`cognitive_interface.finite`](../cognitive_interface/src/cognitive_interface/finite.qvr.md).

## Examples

- [Reading a weighted response](src/interaction/examples/weighted_response.qvr.md) computes the probability that a law of two weighted branches assigns to one action. The mass of the recall action equals its branch weight, $3/4$.

## Checks

From this directory, the following commands resolve the dependencies, build the package and run every `test` in the literate modules.

```sh
qvr lock
qvr build --offline
qvr test --no-cache src
```

The tests compare probabilities in double precision to within $10^{-15}$, and they compare a probability of zero exactly. They establish the stated values for the listed cases. In [`interaction`](src/interaction.qvr.md), the cases are a composed probability of $5/16$, the three probabilities of an interrupted law with its boundary cases $q = 1$ and $q = 0$, a task that reads the response to its own offer, whose records have total probability two, and the gap of the obligation for that task and for two tasks that keep it. In [`interaction.runs`](src/interaction/runs.qvr.md), the cases are the four records of the attempts task with a horizon of three, three of those records at a second rate, and three records that the task cannot produce, and a property checks that the attempts task keeps the obligation.

A QVR test cannot require a run to stop with an error, so `checks/test_refusals.py` drives those runs with `pytest`. It requires an error for an interruption probability outside $[0, 1]$, a gate whose weights total zero, a gate with an infinite weight, the attempts task at a rate of $3/2$, a record with an unknown symbol, and a record of 4000 symbols. It also requires the empty record, a record of 2000 symbols, a valid interruption, and the sequential composition to run. The runs that no module of the package states are in the fixture package `interaction_refusals` under `checks/fixtures`, which has its own `qvr.toml`, because `qvr test` in a package cannot test a module outside that package's namespace. At the workspace root, `qvr ci source --member interaction` stages the dependencies and runs the same checks.

## Versions

The manifest gives version 0.1.0 and requires Quivers 0.98 or later. The workspace's continuous integration checks the package against Quivers 0.98.0 on Python 3.14. The registry name is `@aaronstevenwhite.io/interaction`. See the [changelog](CHANGELOG.md) for the changes in each version.

## License

The package is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder.
