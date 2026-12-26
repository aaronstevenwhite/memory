"""Derive the Model I free-recall values of the recall example independently.

Each gap of the arithmetic after the list is a geometric count of failures,
truncated as the example's latents are (12, 24 and 57 failures), and the
example draws each gap from its truncated law normalized to one. This check
enumerates the three gaps, the eviction of the item during the list and its
rank after it at 40 digits, and requires that every value the example's
tests state agrees with the enumeration to within the stated tolerance. It
then checks that the same enumeration, in double precision, gives the
sixteen Model I predictions printed in Table I of Atkinson and Shiffrin
(1968) to within .016.
"""

import math
from decimal import Decimal, getcontext
from pathlib import Path

import pytest

getcontext().prec = 40

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "recall.qvr.md"

SEARCHES = 34
STAY = Decimal(3) / 4


def truncated(success: Decimal, size: int) -> list[Decimal]:
    """Return the law of a geometric count of failures truncated to `size` values.

    Parameters
    ----------
    success : Decimal
        The probability of success on each trial.
    size : int
        The number of values kept, from 0 to ``size - 1``.

    Returns
    -------
    list[Decimal]
        The kept masses, normalized to sum to one.
    """
    masses = [success * (1 - success) ** x for x in range(size)]
    total = sum(masses, Decimal(0))
    return [m / total for m in masses]


def included(w: Decimal, u: Decimal, dependent: bool) -> Decimal:
    """Return the probability that the searches recover an item.

    Parameters
    ----------
    w : Decimal
        The probability that one search samples the item.
    u : Decimal
        The item's strength.
    dependent : bool
        Whether recoverability is fixed once for the item (Model III).

    Returns
    -------
    Decimal
        The probability of inclusion.
    """
    recovery = 1 - (-u).exp()
    if dependent:
        return recovery * (1 - (1 - w) ** SEARCHES)
    return 1 - (1 - w * recovery) ** SEARCHES


def item_recall(i: int, d: int, seconds: Decimal, dependent: bool) -> Decimal:
    """Return the recall probability of item i of a list of d items.

    Parameters
    ----------
    i : int
        The serial position, from zero.
    d : int
        The length of the list.
    seconds : Decimal
        The seconds per item.
    dependent : bool
        Whether recoverability is fixed once for the item.

    Returns
    -------
    Decimal
        The probability.
    """
    theta = Decimal("0.04") * seconds
    start = 4 - i if i < 4 else 1
    later = d - 4 if i < 4 else d - 1 - i
    listed = 4 * d - 6
    first = truncated(Decimal(3) / 4, 13)
    second = truncated(Decimal(1) / 2, 25)
    third = truncated(Decimal(1) / 4, 58)
    total = Decimal(0)
    for a, pa in enumerate(first):
        for b, pb in enumerate(second):
            for c, pc in enumerate(third):
                gained = 3 * (a + 1) + 2 * (b + 1) + c + 1
                weight = pa * pb * pc
                chance = Decimal(0)
                for h in range(later):
                    held = Decimal(start + h)
                    chance += STAY**h * (1 - STAY) * included(held / (listed + gained), theta * held, dependent)
                for gain in (0, a + 1, a + b + 2, a + b + c + 3):
                    kept = Decimal(start + later + gain)
                    chance += STAY**later / 4 * included(kept / (listed + gained), theta * kept, dependent)
                total += weight * chance
    return total


def stated(call: str) -> tuple[list[str], str]:
    """Return the values and the tolerance that a test of the example states for a call.

    Parameters
    ----------
    call : str
        The expression on the left of ``==``.

    Returns
    -------
    tuple[list[str], str]
        The stated entries (one for a scalar) and the tolerance.

    Raises
    ------
    AssertionError
        If the module states the call on no line, or on more than one.
    """
    lines = [line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()]
    found = [line for line in lines if line.startswith(f"expect {call} == ")]
    assert len(found) == 1, (call, len(found))
    rest = found[0][len(f"expect {call} == "):]
    values, tolerance = rest.split(" within ")
    return [v.strip() for v in values.strip("[]").split(",")], tolerance


def test_six_item_curve() -> None:
    """Check the stated S-6 curve of Model I against the enumeration.

    Raises
    ------
    AssertionError
        If a stated value differs from the enumeration by more than its tolerance.
    """
    values, tolerance = stated("six_items(1.0)")
    assert len(values) == 6
    for i, value in enumerate(values):
        exact = item_recall(i, 6, Decimal(1), False)
        assert abs(Decimal(value) - exact) <= Decimal(tolerance), (i, value, exact)


@pytest.mark.parametrize("position", [0, 5])
def test_fixed_recovery(position: int) -> None:
    """Check a stated Model III value at an end of the S-6 curve.

    Parameters
    ----------
    position : int
        The serial position.

    Raises
    ------
    AssertionError
        If the stated value differs from the enumeration by more than its tolerance.
    """
    values, tolerance = stated(f"fixed_recovery({position})")
    exact = item_recall(position, 6, Decimal(1), True)
    assert abs(Decimal(values[0]) - exact) <= Decimal(tolerance), (values[0], exact)


def fast_recall(i: int, d: int, seconds: float) -> float:
    """Return the Model I recall of item i of d in double precision.

    Parameters
    ----------
    i : int
        The serial position, from zero.
    d : int
        The length of the list.
    seconds : float
        The seconds per item.

    Returns
    -------
    float
        The probability, by the enumeration of `item_recall`.
    """
    theta = 0.04 * seconds
    stay = 0.75
    start = 4 - i if i < 4 else 1
    later = d - 4 if i < 4 else d - 1 - i
    listed = 4 * d - 6
    first = [float(m) for m in truncated(Decimal(3) / 4, 13)]
    second = [float(m) for m in truncated(Decimal(1) / 2, 25)]
    third = [float(m) for m in truncated(Decimal(1) / 4, 58)]

    def inclusion(w: float, u: float) -> float:
        return 1.0 - (1.0 - w * (1.0 - math.exp(-u))) ** SEARCHES

    total = 0.0
    for a, pa in enumerate(first):
        for b, pb in enumerate(second):
            for c, pc in enumerate(third):
                gained = 3 * (a + 1) + 2 * (b + 1) + c + 1
                chance = sum(
                    stay**h * (1 - stay) * inclusion((start + h) / (listed + gained), theta * (start + h))
                    for h in range(later)
                )
                chance += sum(
                    stay**later / 4 * inclusion((start + later + g) / (listed + gained), theta * (start + later + g))
                    for g in (0, a + 1, a + b + 2, a + b + c + 3)
                )
                total += pa * pb * pc * chance
    return total


TABLE_ONE = [
    (20, 1.0, 2, (0.45, 0.37, 0.29, 0.22)),
    (30, 1.0, 12, (0.35, 0.28, 0.22, 0.17)),
    (20, 2.0, 2, (0.61, 0.51, 0.41, 0.32)),
    (40, 1.0, 22, (0.29, 0.23, 0.18, 0.14)),
    (25, 1.0, 7, (0.39, 0.32, 0.25, 0.19)),
    (20, 2.5, 2, (0.66, 0.56, 0.46, 0.35)),
    (32, 1.0, 14, (0.33, 0.27, 0.21, 0.16)),
    (10, 1.0, 7, (0.62, 0.52, 0.42, 0.32)),
    (20, 1.0, 17, (0.45, 0.37, 0.29, 0.22)),
    (30, 1.0, 27, (0.35, 0.28, 0.22, 0.17)),
    (6, 1.0, 3, (0.74, 0.64, 0.52, 0.40)),
    (6, 2.0, 3, (0.88, 0.79, 0.66, 0.52)),
    (11, 1.0, 8, (0.60, 0.50, 0.40, 0.31)),
    (11, 2.0, 8, (0.76, 0.66, 0.54, 0.42)),
    (17, 1.0, 14, (0.49, 0.40, 0.32, 0.24)),
    (17, 2.0, 14, (0.66, 0.56, 0.45, 0.35)),
]


@pytest.mark.parametrize(("d", "seconds", "points", "printed"), TABLE_ONE)
def test_table_one(d: int, seconds: float, points: int, printed: tuple[float, float, float, float]) -> None:
    """Check one list of Table I: the first three positions and the mean of the next `points`.

    Parameters
    ----------
    d : int
        The length of the list.
    seconds : float
        The seconds per item.
    points : int
        The number of positions after the first three averaged into the asymptote.
    printed : tuple[float, float, float, float]
        The printed predictions.

    Raises
    ------
    AssertionError
        If a computed summary differs from the printed one by more than .016.
    """
    curve = [fast_recall(i, d, seconds) for i in range(3 + points)]
    summary = [curve[0], curve[1], curve[2], sum(curve[3:]) / points]
    for computed, value in zip(summary, printed):
        assert abs(computed - value) <= 0.016, (d, seconds, summary, printed)
