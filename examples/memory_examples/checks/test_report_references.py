"""Derive the report-law values of the short-term example independently.

`memory_examples.short_term` states the bin masses of the slots model of
Zhang and Luck (2008) and of slots plus averaging (van den Berg et al., 2012)
by Gauss-Legendre quadrature of closed-form densities. This check recomputes
each stated mass at 40 digits, in mpmath for the quadrature and in Decimal
between its calls, with adaptive quadrature of the von Mises
density and of the von Mises convolution of SI Eq. S11, inverting the Fisher
information by a root search, and requires every stated value to agree with
it to its stated tolerance.
"""

from decimal import Decimal, getcontext
from pathlib import Path

import mpmath
import pytest

mpmath.mp.dps = 40
DIGITS = 40
getcontext().prec = DIGITS

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "short_term.qvr.md"

PUBLISHED_SLOTS = (Decimal("0.7"), Decimal(8))
PUBLISHED_CHUNKS = (3, Decimal(4), Decimal(20))


def decimal(text: str | None) -> Decimal:
    """Return a 40-digit decimal from mpmath's rendering of a number.

    Parameters
    ----------
    text : str | None
        The rendering by ``mpmath.nstr``.

    Returns
    -------
    Decimal
        The number.

    Raises
    ------
    ValueError
        If mpmath rendered no number.
    """
    if text is None:
        raise ValueError("mpmath rendered no number")
    return Decimal(text)


def edge(index: int) -> Decimal:
    """Return the left edge of a response bin.

    Parameters
    ----------
    index : int
        The bin, from 0 to 8; bin 8 gives the right edge of bin 7.

    Returns
    -------
    Decimal
        The edge -pi + index pi / 4.
    """
    return decimal(mpmath.nstr(-mpmath.pi + index * mpmath.pi / 4, DIGITS))


def von_mises(kappa: Decimal, index: int) -> Decimal:
    """Return the mass of a von Mises error over one bin.

    Parameters
    ----------
    kappa : Decimal
        The concentration.
    index : int
        The bin.

    Returns
    -------
    Decimal
        The integral of the density over the bin.
    """
    k = mpmath.mpf(str(kappa))
    scale = 2 * mpmath.pi * mpmath.besseli(0, k)
    left, right = mpmath.mpf(str(edge(index))), mpmath.mpf(str(edge(index + 1)))
    return decimal(mpmath.nstr(mpmath.quad(lambda x: mpmath.exp(k * mpmath.cos(x)) / scale, [left, right]), DIGITS))


def convolved(kappa: Decimal, motor: Decimal, index: int) -> Decimal:
    """Return the mass over one bin of a von Mises measurement with motor noise.

    Parameters
    ----------
    kappa : Decimal
        The concentration of the measurement.
    motor : Decimal
        The concentration of the motor noise.
    index : int
        The bin.

    Returns
    -------
    Decimal
        The integral over the bin of the convolution of the two densities.
    """
    k, m = mpmath.mpf(str(kappa)), mpmath.mpf(str(motor))
    scale = 2 * mpmath.pi * mpmath.besseli(0, k) * mpmath.besseli(0, m)
    left, right = mpmath.mpf(str(edge(index))), mpmath.mpf(str(edge(index + 1)))
    integral = mpmath.quad(
        lambda x: mpmath.besseli(0, mpmath.sqrt(k**2 + m**2 + 2 * k * m * mpmath.cos(x))) / scale,
        [left, right],
    )
    return decimal(mpmath.nstr(integral, DIGITS))


def concentration(information: Decimal) -> Decimal:
    """Return the concentration whose Fisher information is the given value.

    Parameters
    ----------
    information : Decimal
        The Fisher information J.

    Returns
    -------
    Decimal
        The root of kappa I1(kappa) / I0(kappa) = J.
    """
    j = mpmath.mpf(str(information))
    root = mpmath.findroot(
        lambda k: k * mpmath.besseli(1, k) / mpmath.besseli(0, k) - j,
        max(j, mpmath.sqrt(2 * j)),
    )
    return decimal(mpmath.nstr(root, DIGITS))


def slots(stored: Decimal, kappa: Decimal, index: int) -> Decimal:
    """Return a bin mass of the slots model.

    Parameters
    ----------
    stored : Decimal
        The probability that the probed item is in memory.
    kappa : Decimal
        The concentration of the report error.
    index : int
        The bin.

    Returns
    -------
    Decimal
        The mixture of the von Mises mass and the uniform mass 1/8.
    """
    return stored * von_mises(kappa, index) + (1 - stored) / 8


def chunks(capacity: int, unit: Decimal, motor: Decimal, items: int, index: int) -> Decimal:
    """Return a bin mass of slots plus averaging.

    Parameters
    ----------
    capacity : int
        The number of slots K.
    unit : Decimal
        The precision of one chunk.
    motor : Decimal
        The concentration of the motor noise.
    items : int
        The set size N.
    index : int
        The bin.

    Returns
    -------
    Decimal
        With more items than slots, the probed item holds one chunk with
        probability K / N and is otherwise guessed; otherwise it holds
        floor(K / N) + 1 chunks with probability (K mod N) / N and
        floor(K / N) chunks otherwise.
    """
    if items > capacity:
        share = Decimal(capacity) / items
        return share * convolved(concentration(unit), motor, index) + (1 - share) / 8
    low = capacity // items
    share = Decimal(capacity % items) / items
    more = convolved(concentration((low + 1) * unit), motor, index)
    fewer = convolved(concentration(max(low, 1) * unit), motor, index)
    return share * more + (1 - share) * fewer


def stated() -> list[tuple[str, list[str], str, str]]:
    """Return every report-law expectation that the module states.

    Returns
    -------
    list[tuple[str, list[str], str, str]]
        The called define, its arguments, the literal and the tolerance.
    """
    found = []
    for line in SOURCE.read_text(encoding="utf-8").splitlines():
        text = line.strip()
        for name in ("slots_only", "slots_at", "slots_averaging", "chunks_at"):
            if text.startswith(f"expect {name}("):
                call, rest = text[len("expect ") :].split(" == ")
                literal, tolerance = rest.split(" within ")
                arguments = [part.strip() for part in call[len(name) + 1 : -1].split(",")]
                found.append((name, arguments, literal, tolerance))
    return found


def reference(name: str, arguments: list[str]) -> Decimal:
    """Return the independent value of one stated call.

    Parameters
    ----------
    name : str
        The called define.
    arguments : list[str]
        Its arguments as written.

    Returns
    -------
    Decimal
        The value of the call.
    """
    if name == "slots_only":
        return slots(PUBLISHED_SLOTS[0], PUBLISHED_SLOTS[1], int(arguments[1]))
    if name == "slots_at":
        return slots(Decimal(arguments[0]), Decimal(arguments[1]), int(arguments[3]))
    if name == "slots_averaging":
        return chunks(*PUBLISHED_CHUNKS, int(arguments[0]), int(arguments[1]))
    return chunks(
        int(arguments[0]), Decimal(arguments[1]), Decimal(arguments[2]), int(arguments[3]), int(arguments[4])
    )


def test_enough_values_are_stated() -> None:
    """Require the published and the second parameter settings of both models.

    Raises
    ------
    AssertionError
        If fewer than three values are stated for any of the four calls.
    """
    names = [name for name, _, _, _ in stated()]
    for name in ("slots_only", "slots_at", "slots_averaging", "chunks_at"):
        assert names.count(name) >= 3, (name, names.count(name))


@pytest.mark.parametrize(("name", "arguments", "literal", "tolerance"), stated())
def test_stated_value(name: str, arguments: list[str], literal: str, tolerance: str) -> None:
    """Check one stated bin mass against the independent value.

    Parameters
    ----------
    name : str
        The called define.
    arguments : list[str]
        Its arguments as written.
    literal : str
        The stated value.
    tolerance : str
        The stated tolerance.

    Raises
    ------
    AssertionError
        If the stated value is farther from the independent value than its
        tolerance.
    """
    exact = reference(name, arguments)
    assert abs(Decimal(literal) - exact) <= Decimal(tolerance), (literal, exact)
