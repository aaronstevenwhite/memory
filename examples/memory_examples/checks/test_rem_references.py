"""Derive the expected REM.1 values of the recognition example independently.

The laws are recomputed by enumerating every stored value of every
coordinate in exact rational arithmetic, values above the largest probe or
studied value being one value with the mass of the whole geometric tail.
This differs from the example, which draws the class of each coordinate
against the probes. Each expected value written in a QVR test must appear
verbatim in the literate module, so that a changed literal or a changed
derivation fails this check.
"""

from decimal import Decimal
from fractions import Fraction
from itertools import product
from pathlib import Path

import pytest

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "recognition.qvr.md"

G = Fraction(2, 5)
C = Fraction(7, 10)
U = Fraction(1, 2)
T = 2
WORDS = ((6, 1), (3, 2))
TARGET = (6, 1)
FIGURE_CRITERIA = (Fraction(1, 2), Fraction(4, 5), Fraction(1), Fraction(3, 2), Fraction(3))


def stated(call: str, literal: str) -> None:
    """Require that a test of the example states the expectation.

    Parameters
    ----------
    call : str
        The expression on the left of ``==``.
    literal : str
        The expected value as the test writes it.

    Raises
    ------
    AssertionError
        If no line states ``expect call == literal within``.
    """
    text = SOURCE.read_text(encoding="utf-8")
    assert any(
        line.strip().startswith(f"expect {call} == {literal} within") for line in text.splitlines()
    ), f"no test states {call} == {literal}"


def base_rate(value: int) -> Fraction:
    """Return the base rate g (1 - g)^(v - 1) of a positive value.

    Parameters
    ----------
    value : int
        A positive feature value.

    Returns
    -------
    Fraction
        Its base rate.
    """
    return G * (1 - G) ** (value - 1)


def stored_values(studied: int, bound: int) -> list[tuple[int, Fraction]]:
    """Return the law of the value that one coordinate stores.

    Parameters
    ----------
    studied : int
        The studied value.
    bound : int
        The largest value that a probe or a studied word holds; larger
        values are returned as the one value ``bound + 1``.

    Returns
    -------
    list[tuple[int, Fraction]]
        The values and their probabilities, which sum to one.
    """
    empty = (1 - U) ** T
    law = [(0, empty)]
    for value in range(1, bound + 1):
        copied = C if value == studied else Fraction(0)
        law.append((value, (1 - empty) * (copied + (1 - C) * base_rate(value))))
    law.append((bound + 1, (1 - empty) * (1 - C) * (1 - G) ** bound))
    assert sum(mass for _, mass in law) == 1
    return law


def odds(probe: tuple[int, int], images: list[tuple[int, int]]) -> Fraction:
    """Return the odds of a probe: the mean of the likelihood ratios of the images.

    Parameters
    ----------
    probe : tuple[int, int]
        The probe.
    images : list[tuple[int, int]]
        The stored images.

    Returns
    -------
    Fraction
        The odds.
    """
    total = Fraction(0)
    for image in images:
        ratio = Fraction(1)
        for shown, kept in zip(probe, image):
            if kept:
                ratio *= (1 - C + C / base_rate(shown)) if kept == shown else 1 - C
        total += ratio
    return total / len(images)


def stores(distractor: tuple[int, int]) -> list[tuple[Fraction, list[tuple[int, int]]]]:
    """Return every pair of stored images with its probability.

    Parameters
    ----------
    distractor : tuple[int, int]
        The distractor, which bounds the values enumerated.

    Returns
    -------
    list[tuple[Fraction, list[tuple[int, int]]]]
        The probability and the two images of each store.
    """
    bound = max(max(TARGET), max(distractor), max(max(word) for word in WORDS))
    coordinates = [stored_values(value, bound) for word in WORDS for value in word]
    found = []
    for choice in product(*coordinates):
        mass = Fraction(1)
        for _, part in choice:
            mass *= part
        values = [value for value, _ in choice]
        found.append((mass, [(values[0], values[1]), (values[2], values[3])]))
    return found


def records(distractor: tuple[int, int]) -> dict[tuple[bool, bool], Fraction]:
    """Return the joint law of the rejection of the distractor and the acceptance of the target.

    Parameters
    ----------
    distractor : tuple[int, int]
        The distractor.

    Returns
    -------
    dict[tuple[bool, bool], Fraction]
        The probability of each record.
    """
    law = {(r, a): Fraction(0) for r in (False, True) for a in (False, True)}
    for mass, images in stores(distractor):
        law[(odds(distractor, images) < 1, odds(TARGET, images) > 1)] += mass
    return law


def ratings(distractor: tuple[int, int], probe: tuple[int, int]) -> list[Fraction]:
    """Return the law of the rating of a probe under the Fig. 1 criteria of the test.

    Parameters
    ----------
    distractor : tuple[int, int]
        The distractor of the study, which bounds the values enumerated.
    probe : tuple[int, int]
        The probe.

    Returns
    -------
    list[Fraction]
        The probabilities of the ratings 0 to 5.
    """
    law = [Fraction(0)] * 6
    for mass, images in stores(distractor):
        law[sum(1 for cut in FIGURE_CRITERIA if odds(probe, images) > cut)] += mass
    return law


def close(literal: str, exact: Fraction) -> None:
    """Require a stated literal to agree with an exact value to 1e-12.

    Parameters
    ----------
    literal : str
        The value as the test writes it.
    exact : Fraction
        The independently computed value.

    Raises
    ------
    AssertionError
        If they differ by more than 1e-12.
    """
    value = Decimal(exact.numerator) / Decimal(exact.denominator)
    assert abs(Decimal(literal) - value) <= Decimal("1e-12"), (literal, float(exact))


@pytest.mark.parametrize(
    ("distractor", "rejected", "accepted", "literal"),
    [
        ((2, 3), False, False, "0.036276427664756604"),
        ((2, 3), False, True, "0.018858813095563396"),
        ((2, 3), True, False, "0.26870525293780329"),
        ((2, 3), True, True, "0.6761595063018766"),
        ((6, 3), False, False, "0.016363207840353666"),
        ((6, 3), False, True, "0.53670128739744016"),
        ((6, 3), True, False, "0.28861847276220631"),
        ((6, 3), True, True, "0.158317032"),
    ],
)
def test_records(distractor: tuple[int, int], rejected: bool, accepted: bool, literal: str) -> None:
    """Check one record of the Fig. 1 study against the enumeration.

    Parameters
    ----------
    distractor : tuple[int, int]
        The distractor.
    rejected : bool
        Whether the record rejects the distractor.
    accepted : bool
        Whether the record accepts the target.
    literal : str
        The stated probability.

    Raises
    ------
    AssertionError
        If the statement is missing or the value differs.
    """
    call = f"recognition([{distractor[0]}, {distractor[1]}], {str(rejected).lower()}, {str(accepted).lower()})"
    stated(call, literal)
    close(literal, records(distractor)[(rejected, accepted)])


@pytest.mark.parametrize(
    ("first", "status", "category", "literal"),
    [
        (2, "Target", 0, "0.21962550959625832"),
        (2, "Target", 3, "0.145269657"),
        (2, "Target", 5, "0.53527366239744"),
        (2, "Distractor", 0, "0.72735244022016"),
        (2, "Distractor", 1, "0.17270272627968"),
        (2, "Distractor", 5, "0.00596827185984"),
        (6, "Distractor", 0, "0.3506520035260758"),
        (6, "Distractor", 2, "0.019648082716130562"),
        (6, "Distractor", 5, "0.536603978077248"),
    ],
)
def test_figure_ratings(first: int, status: str, category: int, literal: str) -> None:
    """Check one rating of the Fig. 1 model against the enumeration.

    Parameters
    ----------
    first : int
        The distractor's first value; its second is 3.
    status : str
        ``Target`` or ``Distractor``.
    category : int
        The rating.
    literal : str
        The stated probability.

    Raises
    ------
    AssertionError
        If the statement is missing or the value differs.
    """
    stated(f"figure({first}, Rec.{status}, {category})", literal)
    distractor = (first, 3)
    probe = TARGET if status == "Target" else distractor
    close(literal, ratings(distractor, probe)[category])


def test_target_hit() -> None:
    """Check that the top rate at one criterion of one is the hit rate of the joint law.

    Raises
    ------
    AssertionError
        If the statement is missing or the hit rate differs.
    """
    stated("target_hit()", "0.69501831939744")
    law = records((2, 3))
    close("0.69501831939744", law[(False, True)] + law[(True, True)])
