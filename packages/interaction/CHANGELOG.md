# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- Define the `Recorded` signature of a model in a task, whose operation gives the probability of a record, and `Mass`, which gives the total probability of a list of records, in the module `interaction`.
- Add the `Session` signature of a model and a task as two Markov relations over shared alphabets, and `Run`, their join, whose weight is the probability of a record of responses.
- Add `Obligation`, which checks from the task alone that the weight of an offered input does not depend on the response to that input.
- State sequential composition and interruption as programs in the module `interaction`.
- Add the attempts task in the module `interaction.runs`: the `AttemptRate` signature, `Outcomes`, the session `Attempts`, the rate `Quarter`, and `AttemptRuns`, the records of the task with their probabilities at that rate.
- Add the example `weighted_response`.
