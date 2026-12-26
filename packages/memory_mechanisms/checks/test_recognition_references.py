"""Derive the expected values of the recognition tests independently.

The REM.1 laws are recomputed by enumerating every stored image value by
value, in exact rational arithmetic, not by the three classes that
`memory_mechanisms.recognition` draws. The MINERVA 2 laws are recomputed by
enumerating every mask of the stored events. The dual-process law at two
criteria is recomputed from the normal distribution function at 40 digits.
Each expected value written in a QVR test must appear verbatim in the
literate module, so that a changed literal or a changed derivation fails
this check.
"""

from decimal import Decimal
from fractions import Fraction
from itertools import product
from pathlib import Path

import mpmath
import pytest

from quivers.dsl import load
from quivers.program import Program
from quivers.qiec.execution import ExecutionFailure, run_named
from quivers.qiec.numbers import NumberDomain
from quivers.qiec.program_runtime import computation_runtime

mpmath.mp.dps = 40

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_mechanisms" / "recognition.qvr.md"

G = Fraction(2, 5)
C = Fraction(7, 10)
U = Fraction(1, 2)
T = 2
CRITERIA = (Fraction(1, 2), Fraction(1), Fraction(3))


def lines() -> set[str]:
    """Return the stripped lines of the recognition module.

    Returns
    -------
    set[str]
        Every line of the file with surrounding whitespace removed.
    """
    return {line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()}


def stated(call: str, literal: str) -> None:
    """Require that a test of the module states the expectation.

    Parameters
    ----------
    call : str
        The expression on the left of ``==``.
    literal : str
        The expected value as the test writes it.

    Raises
    ------
    AssertionError
        If no line of the module states ``expect call == literal within``.
    """
    assert any(line.startswith(f"expect {call} == {literal} within") for line in lines()), (
        f"no test states {call} == {literal}"
    )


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
    """Return the law of the value a coordinate stores, value by value.

    Values above `bound` share every comparison with the probes, which are
    all at most `bound`, so they are returned as the one value `bound + 1`
    with the mass of the whole tail.

    Parameters
    ----------
    studied : int
        The studied value of the coordinate.
    bound : int
        The largest value that any probe or studied word holds.

    Returns
    -------
    list[tuple[int, Fraction]]
        The stored values with their probabilities; they sum to one.
    """
    empty = (1 - U) ** T
    law = [(0, empty)]
    for value in range(1, bound + 1):
        copied = C if value == studied else Fraction(0)
        law.append((value, (1 - empty) * (copied + (1 - C) * base_rate(value))))
    law.append((bound + 1, (1 - empty) * (1 - C) * (1 - G) ** bound))
    assert sum(mass for _, mass in law) == 1
    return law


def ratio(probe: tuple[int, ...], image: tuple[int, ...]) -> Fraction:
    """Return the likelihood ratio of Eq. 4A of an image against a probe.

    Parameters
    ----------
    probe : tuple[int, ...]
        The probe's feature values.
    image : tuple[int, ...]
        The stored values, zero for an unfilled feature.

    Returns
    -------
    Fraction
        The product of the coordinate factors.
    """
    total = Fraction(1)
    for shown, kept in zip(probe, image):
        if kept == 0:
            continue
        total *= (1 - C + C / base_rate(shown)) if kept == shown else (1 - C)
    return total


def rem_law(words: tuple[tuple[int, ...], ...], probe: tuple[int, ...]) -> list[Fraction]:
    """Return the law of the rating of a probe against the stored words.

    Parameters
    ----------
    words : tuple[tuple[int, ...], ...]
        The studied words.
    probe : tuple[int, ...]
        The probe.

    Returns
    -------
    list[Fraction]
        The probabilities of the ratings 0 to 3 under `CRITERIA`, by the
        number of criteria that the odds exceed strictly.
    """
    bound = max(max(word) for word in words + (probe,))
    coordinates = [stored_values(value, bound) for word in words for value in word]
    width = len(probe)
    law = [Fraction(0)] * (len(CRITERIA) + 1)
    for choice in product(*coordinates):
        mass = Fraction(1)
        for _, part in choice:
            mass *= part
        values = [value for value, _ in choice]
        images = [tuple(values[i * width:(i + 1) * width]) for i in range(len(words))]
        odds = sum(ratio(probe, image) for image in images) / len(images)
        law[sum(1 for cut in CRITERIA if odds > cut)] += mass
    assert sum(law) == 1
    return law


MINERVA_CUTS = (Fraction(-1, 10), Fraction(1, 20), Fraction(1, 10), Fraction(1, 2), Fraction(9, 10))


def minerva_law(
    storage: Fraction, events: list[list[int]], probe: list[int], cuts: tuple[Fraction, ...] = MINERVA_CUTS
) -> list[Fraction]:
    """Return the law of the MINERVA 2 rating over every mask of the events.

    Parameters
    ----------
    storage : Fraction
        The probability that a feature is stored.
    events : list[list[int]]
        The studied events.
    probe : list[int]
        The probe.
    cuts : tuple[Fraction, ...]
        The criteria, in nondecreasing order.

    Returns
    -------
    list[Fraction]
        The probabilities of the ratings 0 to ``len(cuts)``, counting the
        leading criteria that the intensity reaches; an intensity equal to a
        criterion reaches it.
    """
    sites = [(i, j) for i in range(len(events)) for j in range(len(probe))]
    law = [Fraction(0)] * (len(cuts) + 1)
    for keep in product([False, True], repeat=len(sites)):
        mass = Fraction(1)
        for kept in keep:
            mass *= storage if kept else 1 - storage
        intensity = Fraction(0)
        for i, event in enumerate(events):
            trace = [event[j] if keep[i * len(probe) + j] else 0 for j in range(len(probe))]
            support = sum(1 for q, x in zip(probe, trace) if q != 0 or x != 0)
            if support:
                intensity += Fraction(sum(q * x for q, x in zip(probe, trace)), support) ** 3
        rating = 0
        for cut in cuts:
            if intensity < cut:
                break
            rating += 1
        law[rating] += mass
    return law


def close(literal: str, exact: Fraction, tolerance: str) -> None:
    """Require a stated literal to agree with an exact value.

    Parameters
    ----------
    literal : str
        The value as the test writes it.
    exact : Fraction
        The independently computed value.
    tolerance : str
        The largest admissible difference.

    Raises
    ------
    AssertionError
        If the literal is farther than the tolerance from the exact value.
    """
    assert abs(Decimal(literal) - Decimal(exact.numerator) / Decimal(exact.denominator)) <= Decimal(tolerance), (
        literal,
        float(exact),
    )


REM_TWO = (((6, 1), (3, 2)), (6, 1), (2, 3))
REM_THREE = (((2, 1, 3),), (2, 1, 3), (2, 4, 1))

@pytest.mark.parametrize(
    ("call", "literal", "exact"),
    [
        ("stored_class(6, 6, 0)", "0.25", Fraction(1, 4)),
        ("stored_class(6, 6, 1)", "0.5319984", Fraction(3, 4) * (C + (1 - C) * base_rate(6))),
        ("stored_class(6, 2, 1)", "0.054", Fraction(3, 4) * (1 - C) * base_rate(2)),
        ("stored_class(6, 2, 2)", "0.696", Fraction(3, 4) - Fraction(3, 4) * (1 - C) * base_rate(2)),
    ],
)
def test_stored_class(call: str, literal: str, exact: Fraction) -> None:
    """Check the class law of one coordinate against its value-by-value law.

    Parameters
    ----------
    call : str
        The QVR expression.
    literal : str
        The stated value.
    exact : Fraction
        The value from `stored_values`.

    Raises
    ------
    AssertionError
        If the statement is missing or the value differs.
    """
    stated(call, literal)
    close(literal, exact, "1e-15")


def reference_tables() -> dict[str, Fraction]:
    """Return every independently computed REM and MINERVA 2 value by its QVR call.

    Returns
    -------
    dict[str, Fraction]
        The exact value of each call.
    """
    table: dict[str, Fraction] = {}
    for name, (words, target, distractor) in (("rem_two", REM_TWO), ("rem_three", REM_THREE)):
        for status, probe in (("Target", target), ("Distractor", distractor)):
            for category, mass in enumerate(rem_law(words, probe)):
                table[f"{name}({status}, {category})"] = mass
    two = [[1, 1], [1, -1]]
    for status, probe in (("Target", [1, 1]), ("Distractor", [-1, 1])):
        for category, mass in enumerate(minerva_law(Fraction(3, 10), two, probe)):
            table[f"minerva_pair({status}, {category})"] = mass
    one = [[1, 1]]
    for storage, text in ((Fraction(1, 2), "0.5"), (Fraction(3, 10), "0.3")):
        for status, probe in (("Target", [1, 1]), ("Distractor", [1, -1])):
            for category, mass in enumerate(minerva_law(storage, one, probe)):
                table[f"minerva({text}, {status}, {category})"] = mass
    for status, probe in (("Target", [1, 1]), ("Distractor", [1, -1])):
        for category, mass in enumerate(minerva_law(Fraction(1, 2), one, probe, (Fraction(1, 8), Fraction(1)))):
            table[f"minerva_ties({status}, {category})"] = mass
    table["rem_ratio(0)"] = (ratio((6, 1), (6, 1)) + ratio((6, 1), (3, 0))) / 2
    table["rem_ratio(1)"] = ratio((2, 1, 3), (0, 0, 0))
    table["rem_ratio(2)"] = ratio((2, 1, 3), (2, 5, 0))
    return table


def stated_values() -> list[tuple[str, str, str]]:
    """Return every REM and MINERVA 2 expectation that the module states.

    Returns
    -------
    list[tuple[str, str, str]]
        The call, the literal and the tolerance of each such ``expect`` line.
    """
    found = []
    for line in lines():
        if not line.startswith(("expect rem_two(", "expect rem_three(", "expect minerva(", "expect minerva_pair(", "expect minerva_ties(", "expect rem_ratio(")):
            continue
        call, rest = line[len("expect "):].split(" == ")
        literal, tolerance = rest.split(" within ")
        found.append((call, literal, tolerance))
    return found


def test_every_stated_value_is_derived() -> None:
    """Check each stated REM and MINERVA 2 value against the enumeration.

    Raises
    ------
    AssertionError
        If a value is stated for a call the enumeration does not cover, if it
        differs from the enumeration by more than its stated tolerance (and a
        zero tolerance means exact agreement), or if fewer values are stated
        than this check requires.
    """
    table = reference_tables()
    found = stated_values()
    assert len(found) >= 32, len(found)
    for call, literal, tolerance in found:
        assert call in table, call
        close(literal, table[call], tolerance if tolerance != "0" else "0")


@pytest.mark.parametrize(
    ("call", "mean", "cuts", "category", "recalled", "top"),
    [
        ("dual_two(Named, OldNew, 0)", "1.1", ("-0.2", "0.8"), 0, "0.3", True),
        ("dual_two(Named, OldNew, 1)", "1.1", ("-0.2", "0.8"), 1, "0.3", True),
        ("dual_two(Named, OldNew, 2)", "1.1", ("-0.2", "0.8"), 2, "0.3", True),
        ("dual_two(Other, WhichList, 0)", "1.1", ("-0.2", "0.8"), 0, "0.3", False),
        ("dual_two(Lure, OldNew, 2)", "0", ("-0.2", "0.8"), 2, "0", True),
    ],
)
def test_dual_two(call: str, mean: str, cuts: tuple[str, str], category: int, recalled: str, top: bool) -> None:
    """Check the dual-process law at two criteria against the normal distribution function.

    Parameters
    ----------
    call : str
        The QVR expression.
    mean : str
        The mean familiarity.
    cuts : tuple[str, str]
        The two criteria.
    category : int
        The rating.
    recalled : str
        The probability of recollection.
    top : bool
        Whether a recollected item is rated sure old.

    Raises
    ------
    AssertionError
        If no test states the value, or the stated value differs.
    """
    tails = [mpmath.mpf(1)] + [mpmath.ncdf(mpmath.mpf(mean) - mpmath.mpf(c)) for c in cuts] + [mpmath.mpf(0)]
    familiar = tails[category] - tails[category + 1]
    end = 2 if top else 0
    exact = mpmath.mpf(recalled) * (1 if category == end else 0) + (1 - mpmath.mpf(recalled)) * familiar
    matches = [line for line in lines() if line.startswith(f"expect {call} == ")]
    assert len(matches) == 1, call
    literal = matches[0].split(" == ")[1].split(" within ")[0]
    assert abs(mpmath.mpf(literal) - exact) <= mpmath.mpf("1e-15"), (call, literal, exact)


@pytest.fixture(scope="module")
def recognition() -> Program:
    """Load the recognition module once for the refusal checks.

    Returns
    -------
    Program
        The compiled module, its imports resolved from the package source.
    """
    return load(SOURCE, roots=(SOURCE.parents[1],))


@pytest.mark.parametrize(("name", "extent"), [("wrong_configurations", 27), ("wrong_masks", 8)])
def test_wrong_count_is_refused(recognition: Program, name: str, extent: int) -> None:
    """Run a law over too few configurations or masks and require the refusal.

    The run attaches the runtime that ``qvr test`` attaches, so that the
    handler of the program's scores is in place and the refusal comes from
    the law itself.

    Parameters
    ----------
    recognition : Program
        The compiled recognition module.
    name : str
        The computation of the module that passes a wrong count.
    extent : int
        The wrong count that it passes.

    Raises
    ------
    AssertionError
        If the computation returns a value instead of stopping because the
        law is read past its end.
    """
    with pytest.raises(ExecutionFailure, match=f"a gather position is outside an axis of {extent} entries"):
        run_named(
            recognition.qiec,
            name,
            (),
            runtime=computation_runtime(recognition.qiec, name),
            record_trace=False,
            numbers=NumberDomain(real="float64"),
        )
