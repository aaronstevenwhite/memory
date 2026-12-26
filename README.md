# Human Memory

Experiments on human memory ask people to learn something and later to recognize it, recall it, or act on it. Theories of memory differ in what they say is stored and how it is retrieved, but an experiment observes only the responses, and two theories that store different things can predict the same ones. Comparing theories thus requires computing what each predicts for everything that an experiment records.

This workspace provides [QVR](https://quivers.dev/reference/qvr/) packages for doing so. One has operations from which models of memory are built, one runs a model through a task that responds to it, and one states when information becomes available, so that a model of memory can be connected to models of other cognitive systems, such as a parser. Each can be installed separately.

The packages are [literate programs](https://quivers.dev/reference/qvr/literate-modules/). Each module states its definitions mathematically and gives the source of each, and `qvr test` checks the examples.

`memory_mechanisms` provides operations, and a published model is a composition of them. Its [coverage tables](packages/memory_mechanisms/src/memory_mechanisms/coverage.qvr.md) state, for each published model that the package discusses, whether a QVR test checks the composition, whether the correspondence is derived on paper only, or whether the package has only some of the model's parts. No package reproduces a published fit.

## Getting started

The packages require Quivers 0.99 or later with its `layers` extra, on Python 3.14 or later, and the workspace's checks run Quivers 0.99.0 on Python 3.14. The first command below installs Quivers. The second adds one package by its registry name from the directory that contains your project's `qvr.toml`, and it applies once the workspace has a published release. The workspace has no release, and so a package is used by path from a checkout.

```sh
python -m pip install 'quivers[layers]>=0.99'
qvr add @aaronstevenwhite.io/memory_mechanisms
```

In a checkout, `qvr ci layout` at the workspace root lists the members, and `qvr ci source --member memory_examples` builds the [`memory_examples` package](examples/memory_examples/src/memory_examples.qvr.md) against the packages in the checkout and runs its checks. The expected result is that every example passes. Its first calculation, the probability of two "old" responses to one incompletely stored event, is $1/4$.

## Packages

The following table lists the members in the order of the workspace manifest, with the purpose of each and the siblings it depends on directly. None has an optional integration.

| Member | Purpose | Direct siblings |
| --- | --- | --- |
| [`memory_mechanisms`](packages/memory_mechanisms/README.md) | Associations, traces, temporal context, interference, motor adaptation, and response rules, as separate operations from which a model of memory is assembled. | None |
| [`interaction`](packages/interaction/README.md) | The probability of every record that a model can produce in a task, including a task that responds to the participant. A finite model and task are stated as Markov relations whose join gives that probability, and a program gives it as its weight for continuous and timed models. | None |
| [`cognitive_interface`](packages/cognitive_interface/README.md) | Events with occurrence and availability times, and timed models that connect models of parsing, memory, and vision using only available information. | None |

Two members use [Time Series](https://github.com/quivers-dev/timeseries). `memory_mechanisms` uses `observation` and `chronometry`, and `cognitive_interface` uses `clocks`. Only `interaction` depends exclusively on the Quivers standard library. Given a task and a memory model, it computes the probability of a record. `cognitive_interface` fixes how times and availability are represented and makes no claim about what a linked model represents.

## Examples

- [Memory examples](examples/memory_examples/src/memory_examples.qvr.md) places memory models in experimental tasks and computes the probability of every record, for recognition, recall, short-term and episodic memory, semantic search, forgetting, consolidation, motor adaptation, prospective memory, and cued recall. It uses `memory_mechanisms` and `interaction`, and its source is `examples/memory_examples`. Run `qvr ci source --member memory_examples` at the workspace root to check it.

The `memory_examples` package combines more than one package of the workspace. Each package also includes examples that need only the package and its dependencies.

## Development

The workspace root holds `qvr-workspace.toml`, which lists the publishable members under `packages/`, and `.github/qvr-ci.toml`, which registers the `memory_examples` package under `examples/` for the source check. Each member has its own `qvr.toml`, README, changelog, and license.

Run `qvr ci layout` at the workspace root to check the member manifests, and `qvr ci source --member MEMBER` for each member and for the `memory_examples` package. The source check stages sibling dependencies by path and runs the literate examples. Reusable libraries have no lockfile and resolve their dependencies afresh. The checks need no data and run on Linux.

## Releases

The workspace identifier is `human_memory`, and the GitHub repository is [`aaronstevenwhite/human-memory`](https://github.com/aaronstevenwhite/human-memory). The [workspace changelog](CHANGELOG.md) records the changes shared by the members.

A workspace release records its Git commit and the selected version of each member. Set member versions in their `qvr.toml` files and the workspace version in `.github/qvr-ci.toml`.

### Prerequisites

The workspace must be in the public `aaronstevenwhite/human-memory` repository that `.github/qvr-ci.toml` specifies, since consumers fetch member sources at the published Git commit. The Quivers version that the setup action pins must be available on PyPI.

### Checks before a release

On pull requests and pushes to `main`, the layout job checks the member manifests. The source job builds each member, and the `memory_examples` package that `[source]` in `.github/qvr-ci.toml` lists, against its path-linked siblings and runs its literate checks on Linux. The setup action pins the released Quivers version.

### Publishing a release

1. Set each changed member's version and changelog, raise dependency minimums where required, and set the workspace version in `.github/qvr-ci.toml`.
2. Merge to `main` and wait for the layout job and every source job to pass on the merge commit.
3. Tag that commit `vMAJOR.MINOR.PATCH` and publish a stable GitHub release. For the initial release, save the notes as `release-notes.md` and use these commands.

   ```sh
   git tag -a v0.1.0 -m "Human Memory 0.1.0"
   git push origin v0.1.0
   gh release create v0.1.0 --verify-tag --title "Human Memory 0.1.0" --notes-file release-notes.md
   ```

4. The verified-tag job writes a publication plan, and the publisher then writes the member records before the workspace record. Publication starts without an approval step, so publish the GitHub release only when the members are ready.
5. The public verification job installs the published workspace and its members in a fresh consumer.

A publication resumed after an interruption reuses records that already match the plan's source and versions.

### Publishing credential

Set `QVR_ATPROTO_APP_PASSWORD` as a secret in the `package-index` environment using a dedicated app password for `aaronstevenwhite.io`. Configure the environment to permit only version tags, so that only the publishing step receives the password. The Quivers reference explains [package publication and grants](https://quivers.dev/reference/qvr/packages/#publish-and-grant-a-name).

## License

The workspace is distributed under the MIT License. The [license file](LICENSE) names Aaron Steven White as the copyright holder, and each member's README links the license file distributed with that member.
