# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and versions follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - Unreleased

### Added

- Define the `Clock` signature with `Order`, which counts the failures of the order law that a clock's times must satisfy, the `Payload` signature, and events with the times at which they occurred and became available, in the module `cognitive_interface`.
- Add the `HistoryCut` signature, whose equation relates two successive time restrictions to one, its instance `EventPrefix` for lists of events, and the `Observe` module, which evaluates a process over any history that provides such a restriction.
- Add timed models in the module `cognitive_interface.finite`: the check `Admitted` of timed inputs against a clock, with the problem `InvalidClock` of the family `ClockProblem`, the `TimedModel` signature, and `Timed`, which gives the probability of a record once the inputs are admitted.
- State the conditions for combining models and for connecting a grammar, a semantic theory, or a parser, in the modules `cognitive_interface.composition` and `cognitive_interface.adapters`.
- Add the example `active_perception`.
