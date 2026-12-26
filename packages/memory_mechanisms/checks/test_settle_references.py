"""Derive the laws of the drawn-site Hopfield tests by enumerating schedules.

`memory_mechanisms.association` states the law of the state that three
asynchronous attempts reach when each attempted site is drawn uniformly. This
check enumerates every schedule of three sites, runs the updates of Hopfield
(1982) with a zero threshold in exact rational arithmetic, and requires each
probability that a test of the module states to agree with the enumeration.
"""

from decimal import Decimal
from fractions import Fraction
from itertools import product
from pathlib import Path

import pytest

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_mechanisms" / "association.qvr.md"


def store(pattern: tuple[int, ...]) -> list[list[int]]:
    """Return the weights that store one binary pattern.

    Parameters
    ----------
    pattern : tuple[int, ...]
        The stored pattern of zeros and ones.

    Returns
    -------
    list[list[int]]
        The outer product of the centered pattern 2 v - 1 with itself, with a
        zero diagonal.
    """
    centered = [2 * bit - 1 for bit in pattern]
    return [[0 if i == j else centered[i] * centered[j] for j in range(len(pattern))] for i in range(len(pattern))]


def settle(weights: list[list[int]], start: tuple[int, ...], schedule: tuple[int, ...]) -> tuple[int, ...]:
    """Return the state that a schedule of asynchronous attempts reaches.

    Parameters
    ----------
    weights : list[list[int]]
        The weights of the network.
    start : tuple[int, ...]
        The initial binary state.
    schedule : tuple[int, ...]
        The attempted site of each attempt, in order.

    Returns
    -------
    tuple[int, ...]
        The final state; a site whose field is zero keeps its bit.
    """
    state = list(start)
    for site in schedule:
        field = sum(weights[site][j] * state[j] for j in range(len(state)))
        if field > 0:
            state[site] = 1
        elif field < 0:
            state[site] = 0
    return tuple(state)


def law(pattern: tuple[int, ...], start: tuple[int, ...]) -> dict[tuple[int, ...], Fraction]:
    """Return the law of the state reached by three uniformly drawn attempts.

    Parameters
    ----------
    pattern : tuple[int, ...]
        The stored pattern.
    start : tuple[int, ...]
        The initial state.

    Returns
    -------
    dict[tuple[int, ...], Fraction]
        The probability of each reachable state.
    """
    weights = store(pattern)
    units = len(pattern)
    reached: dict[tuple[int, ...], Fraction] = {}
    for schedule in product(range(units), repeat=3):
        state = settle(weights, start, schedule)
        reached[state] = reached.get(state, Fraction(0)) + Fraction(1, units**3)
    return reached


def stated_lines() -> set[str]:
    """Return the stripped lines of the association module.

    Returns
    -------
    set[str]
        Every line of the module with surrounding whitespace removed.
    """
    return {line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()}


def written(state: tuple[int, ...]) -> str:
    """Return a state as the QVR tests write it.

    Parameters
    ----------
    state : tuple[int, ...]
        A binary state.

    Returns
    -------
    str
        The state as a list of reals, such as ``[1.0, 0.0, 1.0]``.
    """
    return "[" + ", ".join(f"{bit}.0" for bit in state) + "]"


@pytest.mark.parametrize(
    ("call", "pattern", "start", "target", "literal"),
    [
        ("drawn", (1, 1, 0), (1, 0, 1), (1, 1, 0), "0.2222222222222222"),
        ("drawn", (1, 1, 0), (1, 0, 1), (0, 0, 1), "0.48148148148148145"),
        ("drawn", (1, 1, 0), (1, 0, 1), (1, 0, 0), "0.25925925925925924"),
        ("drawn", (1, 1, 0), (1, 0, 1), (1, 0, 1), "0.037037037037037035"),
        ("drawn", (1, 1, 0), (1, 0, 1), (0, 0, 0), "0.0"),
        ("drawn_four", (1, 1, 0, 0), (1, 0, 1, 1), (0, 0, 1, 1), "0.578125"),
        ("drawn_four", (1, 1, 0, 0), (1, 0, 1, 1), (1, 0, 1, 1), "0.421875"),
        ("drawn_four", (1, 1, 0, 0), (1, 0, 1, 1), (1, 1, 0, 0), "0.0"),
    ],
)
def test_stated_probability(
    call: str, pattern: tuple[int, ...], start: tuple[int, ...], target: tuple[int, ...], literal: str
) -> None:
    """Check one stated probability against the enumeration of schedules.

    Parameters
    ----------
    call : str
        The QVR define that the test calls.
    pattern : tuple[int, ...]
        The stored pattern.
    start : tuple[int, ...]
        The initial state.
    target : tuple[int, ...]
        The state whose probability is stated.
    literal : str
        The probability as the test writes it.

    Raises
    ------
    AssertionError
        If no test states the value, or if it is farther than 1e-15 from the
        enumeration.
    """
    expression = f"{call}({written(target)})"
    assert any(line.startswith(f"expect {expression} == {literal} within") for line in stated_lines()), expression
    exact = law(pattern, start).get(target, Fraction(0))
    assert abs(Decimal(literal) - Decimal(exact.numerator) / Decimal(exact.denominator)) <= Decimal("1e-15"), (
        literal,
        float(exact),
    )
