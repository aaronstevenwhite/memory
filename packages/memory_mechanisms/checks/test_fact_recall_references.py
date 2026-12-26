"""Derive the expected values of the fact-recall example and require its refusals.

The probability of recall of the scaled-age model of van der Velde et al.
(2026) is recomputed in exact rational arithmetic from Eqs. 1, 2 and 5 of the
source, at unit decay, unit noise and a zero threshold, where the logistic of
the log activation is the activation over one plus the activation. Each
expected value written in a QVR test must appear verbatim in the literate
module. A between-session scale outside the interval [0, 1], to which the
source constrains it, must be stated as the refused outcome that carries it.
"""

from fractions import Fraction
from pathlib import Path

import pytest

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_mechanisms" / "examples" / "fact_recall.qvr.md"
WITHIN = (Fraction(1), Fraction(3))
BETWEEN = Fraction(6)


def lines() -> set[str]:
    """Return the stripped lines of the fact-recall module.

    Returns
    -------
    set[str]
        Every line of the file with surrounding whitespace removed.
    """
    return {line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()}


def recall(scale: Fraction) -> Fraction:
    """Return the probability of recall at unit decay, unit noise and zero threshold.

    Parameters
    ----------
    scale : Fraction
        The factor h on the time between sessions.

    Returns
    -------
    Fraction
        $\\sum_j t_j^{-1} / (1 + \\sum_j t_j^{-1})$ with $t_j = t_{w,j} + h t_b$.
    """
    activation = sum((Fraction(1) / (age + scale * BETWEEN) for age in WITHIN), Fraction(0))
    return activation / (Fraction(1) + activation)


@pytest.mark.parametrize(
    ("call", "scale", "exact"),
    [
        ("probability(two_sessions())", Fraction(1, 2), Fraction(5, 17)),
        ("probability(clock_time())", Fraction(1), Fraction(16, 79)),
        ("probability(no_break())", Fraction(0), Fraction(4, 7)),
    ],
)
def test_recall_probability(call: str, scale: Fraction, exact: Fraction) -> None:
    """Check a stated probability against Eqs. 1, 2 and 5 in exact arithmetic.

    Parameters
    ----------
    call : str
        The expression on the left of ``==`` in the QVR test.
    scale : Fraction
        The factor h that the call passes.
    exact : Fraction
        The probability as the comment above the call states it.

    Raises
    ------
    AssertionError
        If the derivation differs from the stated fraction, or the test line
        is missing or farther than one part in 10^16 from it.
    """
    assert recall(scale) == exact
    matches = [line for line in lines() if line.startswith(f"expect {call} == ")]
    assert len(matches) == 1, call
    literal = matches[0].split(" == ")[1].split(" within ")[0]
    assert abs(Fraction(literal) - exact) <= Fraction(1, 10**16), (call, literal, exact)


@pytest.mark.parametrize(("name", "scale"), [("stretched", "1.5"), ("reversed", "-0.5")])
def test_scale_outside_the_unit_interval_is_refused(name: str, scale: str) -> None:
    """Require the module to state the refused outcome at h = 3/2 and h = -1/2.

    Parameters
    ----------
    name : str
        The computation of the module that passes the scale.
    scale : str
        The scale as the computation passes it and the refusal carries it.

    Raises
    ------
    AssertionError
        If the computation does not pass that scale or no test states that
        its outcome is the refusal carrying it.
    """
    assert f"recall_probability[2]([1.0, 3.0], 6.0, {scale}, 1.0, 0.0, 1.0)" in lines()
    assert f"expect refused_scale({name}()) == {scale} within 0" in lines()
