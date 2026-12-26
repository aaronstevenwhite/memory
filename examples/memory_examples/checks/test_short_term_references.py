"""Derive the lag curves and repeated tests of the short-term example independently.

The buffer of Atkinson and Shiffrin (1968, §IV) is enumerated explicitly as
an ordered tuple of tokens, oldest first. A token is a cue, or ``T`` for the
studied target pairing, whose cue is 0. Every branch of the admission,
eviction and cue draws is followed. The target's LTS strength grows by
theta on each trial it is resident, stays fixed on the trial that evicts
it, and is multiplied by tau on each later trial. A target in the buffer
at test is answered correctly; otherwise it is retrieved with probability
1 - exp(-strength) and guessed among 26 responses. Every value that the
example's tests state must agree with the enumeration to within the
stated tolerance.
"""

import math
from itertools import permutations
from pathlib import Path

import didactic.api as dx
import pytest

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "short_term.qvr.md"

GUESS = 1.0 / 26.0


class State(dx.Model):
    """The buffer and the target's strength after a trial.

    Attributes
    ----------
    buffer : tuple[str, ...]
        The tokens in the buffer, oldest first.
    strength : float
        The target's LTS strength.
    resident : bool
        Whether the target is in the buffer.
    first : float
        Whether the first test was answered correctly (1 or 0), for the
        repeated design; 1 elsewhere.
    """

    buffer: tuple[str, ...]
    strength: float
    resident: bool
    first: float


class Design(dx.Model):
    """The parameters of one experiment.

    Attributes
    ----------
    size : int
        The number of places r.
    cues : int
        The number of cues s.
    admission : float
        The probability alpha that a new pairing enters.
    theta : float
        The strength gained on each resident trial.
    tau : float
        The decay of strength on each trial outside the buffer.
    delta : float
        The eviction parameter; zero means uniform eviction.
    """

    size: int
    cues: int
    admission: float
    theta: float
    tau: float
    delta: float


def eviction(design: Design) -> list[float]:
    """Return the law of the evicted place, oldest first.

    Parameters
    ----------
    design : Design
        The experiment.

    Returns
    -------
    list[float]
        The probability of evicting each place.
    """
    r = design.size
    if design.delta == 0:
        return [1.0 / r] * r
    z = 1 - (1 - design.delta) ** r
    return [design.delta * (1 - design.delta) ** k / z for k in range(r)]


def add(law: dict[State, float], state: State, mass: float) -> None:
    """Add mass to a state of a law.

    Parameters
    ----------
    law : dict[State, float]
        The law, updated in place.
    state : State
        The state.
    mass : float
        The mass added.
    """
    law[state] = law.get(state, 0.0) + mass


def entries(design: Design, buffer: tuple[str, ...], token: str, mass: float) -> list[tuple[float, tuple[str, ...]]]:
    """Return the buffers after a new token is offered, with their probabilities.

    Parameters
    ----------
    design : Design
        The experiment.
    buffer : tuple[str, ...]
        The buffer before.
    token : str
        The offered token.
    mass : float
        The probability carried in.

    Returns
    -------
    list[tuple[float, tuple[str, ...]]]
        The probability of each resulting buffer.
    """
    out = []
    if design.admission < 1:
        out.append((mass * (1 - design.admission), buffer))
    for k, w in enumerate(eviction(design)):
        out.append((mass * design.admission * w, buffer[:k] + buffer[k + 1:] + (token,)))
    return out


def studied(design: Design, all_different: bool) -> dict[State, float]:
    """Return the law after the target is studied.

    Parameters
    ----------
    design : Design
        The experiment.
    all_different : bool
        Whether every cue is new, so that no cue repeats.

    Returns
    -------
    dict[State, float]
        The law of the state.
    """
    if all_different:
        starts = [tuple(f"x{k}" for k in range(design.size))]
    else:
        starts = [tuple(str(t) for t in b) for b in permutations(range(design.cues), design.size)]
    law: dict[State, float] = {}
    for buffer in starts:
        w0 = 1.0 / len(starts)
        if not all_different and "0" in buffer:
            branches = [(w0, tuple("T" if t == "0" else t for t in buffer))]
        else:
            branches = entries(design, buffer, "T", w0)
        for w, kept in branches:
            resident = "T" in kept
            add(law, State(buffer=kept, strength=design.theta if resident else 0.0, resident=resident, first=1.0), w)
    return law


def trial(design: Design, law: dict[State, float], draws: list[tuple[float, str]], repeats: bool) -> dict[State, float]:
    """Return the law after one intervening study trial.

    Parameters
    ----------
    design : Design
        The experiment.
    law : dict[State, float]
        The law before the trial.
    draws : list[tuple[float, str]]
        The probability of each cue studied on the trial.
    repeats : bool
        Whether a cue already in the buffer refreshes its place instead of entering.

    Returns
    -------
    dict[State, float]
        The law after the trial.
    """
    new: dict[State, float] = {}
    for state, p in law.items():
        for wz, z in draws:
            if repeats and z in state.buffer:
                branches = [(p * wz, state.buffer)]
            else:
                branches = entries(design, state.buffer, z, p * wz)
            for w, kept in branches:
                now = "T" in kept
                if now:
                    strength = state.strength + design.theta
                elif state.resident:
                    strength = state.strength
                else:
                    strength = state.strength * design.tau
                add(new, State(buffer=kept, strength=strength, resident=now, first=state.first), w)
    return new


def correct(state: State) -> float:
    """Return the probability of a correct answer at a test of the target.

    Parameters
    ----------
    state : State
        The state at the test.

    Returns
    -------
    float
        The probability.
    """
    return 1.0 if state.resident else 1 - (1 - GUESS) * math.exp(-state.strength)


def lag_curve(design: Design, lag: int, schedule: str, all_different: bool = False) -> float:
    """Return the probability correct at a lag.

    Parameters
    ----------
    design : Design
        The experiment.
    lag : int
        The number of intervening trials.
    schedule : str
        ``uniform`` for cues drawn among the other s - 1, or a cue studied on every trial.
    all_different : bool
        Whether every cue is new.

    Returns
    -------
    float
        The probability.
    """
    law = studied(design, all_different)
    for t in range(lag):
        if all_different:
            draws = [(1.0, f"y{t}")]
        elif schedule == "uniform":
            draws = [(1.0 / (design.cues - 1), str(z)) for z in range(1, design.cues)]
        else:
            draws = [(1.0, schedule)]
        law = trial(design, law, draws, not all_different)
    return sum(p * correct(state) for state, p in law.items())


def repeated(design: Design, before: int, after: int) -> tuple[float, float]:
    """Return the second-test and both-tests probabilities of Experiment 3.

    At the restudy a target in the buffer stays; a target outside it that
    was retrieved from LTS at the first test is not entered; otherwise it
    enters with probability alpha.

    Parameters
    ----------
    design : Design
        The experiment, with uniform eviction.
    before : int
        The trials before the first test.
    after : int
        The trials between the restudy and the second test.

    Returns
    -------
    tuple[float, float]
        The probability that the second test is correct, and that both are.
    """
    draws = [(1.0 / (design.cues - 1), str(z)) for z in range(1, design.cues)]
    law = studied(design, False)
    for _ in range(before):
        law = trial(design, law, draws, True)
    restudied: dict[State, float] = {}
    for state, p in law.items():
        if state.resident:
            add(restudied, State(buffer=state.buffer, strength=state.strength + design.theta, resident=True, first=1.0), p)
            continue
        retrieved = 1 - math.exp(-state.strength)
        decayed = state.strength * design.tau
        add(restudied, State(buffer=state.buffer, strength=decayed, resident=False, first=1.0), p * retrieved)
        for first, wc in ((1.0, GUESS), (0.0, 1 - GUESS)):
            for w, kept in entries(design, state.buffer, "T", p * (1 - retrieved) * wc):
                entered = "T" in kept
                strength = state.strength + design.theta if entered else decayed
                add(restudied, State(buffer=kept, strength=strength, resident=entered, first=first), w)
    law = restudied
    for _ in range(after):
        law = trial(design, law, draws, True)
    second = sum(p * correct(state) for state, p in law.items())
    both = sum(p * correct(state) * state.first for state, p in law.items())
    return second, both


REPAIRED = Design(size=2, cues=6, admission=0.39, theta=0.40, tau=0.93, delta=0.0)
ALL_DIFFERENT = Design(size=2, cues=6, admission=0.17, theta=0.52, tau=0.90, delta=0.0)
COVERT = Design(size=3, cues=6, admission=0.58, theta=0.97, tau=0.90, delta=0.0)
OVERT = Design(size=3, cues=6, admission=1.0, theta=0.97, tau=0.90, delta=0.63)
REPEATED = Design(size=3, cues=8, admission=0.65, theta=1.24, tau=0.82, delta=0.0)


def stated(call: str) -> tuple[float, float]:
    """Return the value and tolerance that a test of the example states for a call.

    Parameters
    ----------
    call : str
        The expression on the left of ``==``.

    Returns
    -------
    tuple[float, float]
        The stated value and the tolerance.

    Raises
    ------
    AssertionError
        If the module states the call on no line, or on more than one.
    """
    lines = [line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()]
    found = [line for line in lines if line.startswith(f"expect {call} == ")]
    assert len(found) == 1, (call, len(found))
    value, tolerance = found[0][len(f"expect {call} == "):].split(" within ")
    return float(value), float(tolerance)


@pytest.mark.parametrize(
    ("call", "design", "lag", "schedule", "all_different"),
    [
        (f"Mixture.accuracy({name}, {lag})", design, lag, "uniform", name == "AllDifferent")
        for name, design in (("Repaired", REPAIRED), ("AllDifferent", ALL_DIFFERENT), ("Covert", COVERT))
        for lag in (1, 2, 4)
    ]
    + [(f"all_same({lag})", REPAIRED, lag, "1", False) for lag in (1, 2, 3, 4)]
    + [(f"overt_accuracy({lag})", OVERT, lag, "uniform", False) for lag in (1, 2, 3, 4)],
)
def test_lag_curves(call: str, design: Design, lag: int, schedule: str, all_different: bool) -> None:
    """Check one stated point of a lag curve.

    Parameters
    ----------
    call : str
        The call whose stated value is checked.
    design : Design
        The experiment.
    lag : int
        The lag.
    schedule : str
        The schedule of intervening cues.
    all_different : bool
        Whether every cue is new.

    Raises
    ------
    AssertionError
        If the stated value differs from the enumeration by more than its tolerance.
    """
    value, tolerance = stated(call)
    exact = lag_curve(design, lag, schedule, all_different)
    assert abs(value - exact) <= tolerance, (call, value, exact)


@pytest.mark.parametrize(("before", "after", "joint"), [(1, 1, False), (1, 1, True), (2, 1, False), (4, 1, False), (2, 2, True)])
def test_repeated_pairing(before: int, after: int, joint: bool) -> None:
    """Check one stated value of the two tests of Experiment 3.

    Parameters
    ----------
    before : int
        The trials before the first test.
    after : int
        The trials between the restudy and the second test.
    joint : bool
        Whether the stated value is that both tests are correct.

    Raises
    ------
    AssertionError
        If the stated value differs from the enumeration by more than its tolerance.
    """
    value, tolerance = stated(f"second_test({before}, {after}, {'true' if joint else 'false'})")
    second, both = repeated(REPEATED, before, after)
    exact = both if joint else second
    assert abs(value - exact) <= tolerance, (before, after, joint, value, exact)
