"""Derive the Experiment 8 serial-position curves of the recall example independently.

Every history of the rehearsal buffer of Atkinson and Shiffrin (1968, §V.A)
is enumerated explicitly. Items are presented one per slot; an arriving
item enters the newest place, and once the buffer holds r items it first
evicts the item in place i (1 = oldest) with probability
delta (1 - delta)^(i - 1) / [1 - (1 - delta)^r]. After every presentation
comes one interval in which the residents accrue transfer: Model I accrues
theta / j per interval with j residents, and Models II and III store a copy
with probability theta / j per interval. Each curve that the example's
test states must agree with the enumeration to within the stated tolerance.
"""

import math
from collections.abc import Callable
from pathlib import Path

import didactic.api as dx
import pytest

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "recall.qvr.md"

PLACES = 5
CHOICES = 4


class Occupancy(dx.Model):
    """The occupancies of the buffer during the intervals that one item spent in it.

    Attributes
    ----------
    sizes : tuple[int, ...]
        The number of residents in each interval.
    """

    sizes: tuple[int, ...]


class History(dx.Model):
    """One history of the buffer over a list.

    Attributes
    ----------
    probability : float
        The probability of the history.
    residents : tuple[int, ...]
        The items in the buffer at test.
    occupancies : tuple[Occupancy, ...]
        The occupancies of each item, in input order.
    """

    probability: float
    residents: tuple[int, ...]
    occupancies: tuple[Occupancy, ...]


def eviction(delta: float, size: int) -> list[float]:
    """Return the law of the evicted place of a full buffer.

    Parameters
    ----------
    delta : float
        The eviction parameter.
    size : int
        The number of residents, oldest first.

    Returns
    -------
    list[float]
        The probability of evicting each place.
    """
    z = 1 - (1 - delta) ** PLACES
    return [delta * (1 - delta) ** i / z for i in range(size)]


def histories(d: int, delta: float) -> list[History]:
    """Return every history of the buffer over a list of d items.

    Parameters
    ----------
    d : int
        The length of the list.
    delta : float
        The eviction parameter.

    Returns
    -------
    list[History]
        The histories, with their probabilities.
    """
    out: list[History] = []

    def present(k: int, buffer: tuple[int, ...], occupied: tuple[tuple[int, ...], ...], mass: float) -> None:
        if k == d:
            out.append(
                History(
                    probability=mass,
                    residents=buffer,
                    occupancies=tuple(Occupancy(sizes=sizes) for sizes in occupied),
                )
            )
            return
        if len(buffer) < PLACES:
            choices: list[tuple[int, float]] = [(-1, 1.0)]
        else:
            choices = list(enumerate(eviction(delta, len(buffer))))
        for index, q in choices:
            kept = tuple(x for place, x in enumerate(buffer) if place != index) + (k,)
            grown = tuple(sizes + (len(kept),) if x in kept else sizes for x, sizes in enumerate(occupied))
            present(k + 1, kept, grown, mass * q)

    present(0, (), tuple(() for _ in range(d)), 1.0)
    return out


def strength_curve(d: int, delta: float, theta: float, decay: float, scale: float, guess: bool) -> list[float]:
    """Return the Model I curve, or its most confident rating, by item.

    Parameters
    ----------
    d : int
        The length of the list.
    delta : float
        The eviction parameter.
    theta : float
        The transfer per interval, divided among the residents.
    decay : float
        The decay of strength per later item.
    scale : float
        The factor on the strength in the recovery probability.
    guess : bool
        Whether an unrecovered item is guessed among the choices.

    Returns
    -------
    list[float]
        The probability of a correct (or most confident) response to each item.
    """
    curve = [0.0] * d
    for history in histories(d, delta):
        for i in range(d):
            if i in history.residents:
                curve[i] += history.probability
                continue
            strength = sum(theta / j for j in history.occupancies[i].sizes)
            recovered = 1 - math.exp(-scale * strength * decay ** (d - 1))
            curve[i] += history.probability * (recovered + (1 - recovered) / CHOICES if guess else recovered)
    return curve


def copies(probabilities: list[float]) -> dict[int, float]:
    """Return the law of the number of stored copies among independent items.

    Parameters
    ----------
    probabilities : list[float]
        The probability that each item has a copy.

    Returns
    -------
    dict[int, float]
        The probability of each count.
    """
    law = {0: 1.0}
    for q in probabilities:
        new: dict[int, float] = {}
        for m, w in law.items():
            new[m] = new.get(m, 0.0) + w * (1 - q)
            new[m + 1] = new.get(m + 1, 0.0) + w * q
        law = new
    return law


def search_curve(d: int, delta: float, theta: float, search: bool) -> list[float]:
    """Return the curve of Model II (search) or Model III (disruption), by item.

    Parameters
    ----------
    d : int
        The length of the list.
    delta : float
        The eviction parameter.
    theta : float
        The probability per interval of storing a copy, divided among the residents.
    search : bool
        Whether retrieval is three searches (Model II) or disruption with
        parameter .25 by each other copy (Model III).

    Returns
    -------
    list[float]
        The probability of a correct response to each item.
    """
    curve = [0.0] * d
    for history in histories(d, delta):
        stored = [1 - math.prod(1 - theta / j for j in history.occupancies[i].sizes) for i in range(d)]
        for i in range(d):
            if i in history.residents:
                curve[i] += history.probability
                continue
            found = 0.0
            for others, w in copies([stored[k] for k in range(d) if k != i]).items():
                m = others + 1
                found += w * (1 - (1 - 1 / m) ** 3 if search else 1 / (1 + (m - 1) * 0.25))
            correct = stored[i] * found
            curve[i] += history.probability * (correct + (1 - correct) / CHOICES)
    return curve


def stated(call: str) -> tuple[list[float], float]:
    """Return the vector and tolerance that a test of the example states for a call.

    Parameters
    ----------
    call : str
        The expression on the left of ``==``.

    Returns
    -------
    tuple[list[float], float]
        The stated entries and the tolerance.

    Raises
    ------
    AssertionError
        If the module states the call on no line, or on more than one.
    """
    lines = [line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()]
    found = [line for line in lines if line.startswith(f"expect {call} == ")]
    assert len(found) == 1, (call, len(found))
    values, tolerance = found[0][len(f"expect {call} == "):].split(" within ")
    return [float(v) for v in values.strip("[]").split(",")], float(tolerance)


@pytest.mark.parametrize(
    ("call", "curve"),
    [
        ("InterferenceCurve.curve(8, 2.0, 0.38)", lambda: strength_curve(8, 0.38, 2.0, 0.85, 1.0, True)),
        ("ConfidentCurve.curve(8, 2.0, 0.38)", lambda: strength_curve(8, 0.38, 2.0, 0.85, 0.66, False)),
        ("SearchCurve.curve(7, 2.0, 0.39)", lambda: search_curve(7, 0.39, 0.72, True)),
        ("DisruptionCurve.curve(7, 2.0, 0.38)", lambda: search_curve(7, 0.38, 0.80, False)),
    ],
)
def test_experiment_eight(call: str, curve: Callable[[], list[float]]) -> None:
    """Check one stated Experiment 8 curve against the enumeration.

    Parameters
    ----------
    call : str
        The call whose stated value is checked.
    curve : Callable[[], list[float]]
        Computes the enumerated curve.

    Raises
    ------
    AssertionError
        If a stated entry differs from the enumeration by more than its tolerance.
    """
    values, tolerance = stated(call)
    expected = curve()
    padded = expected + [0.0] * (len(values) - len(expected))
    assert len(values) == 8
    for i, (value, exact) in enumerate(zip(values, padded)):
        assert abs(value - exact) <= tolerance, (call, i, value, exact)
