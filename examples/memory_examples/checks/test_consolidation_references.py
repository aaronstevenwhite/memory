"""Derive the expected values of the consolidation tests from the equations of the sources.

The cascade occupancies are recomputed in exact rational arithmetic by
applying the occupancy jumps of Eqs. 7 to 12 of Fusi, Drew and Abbott (2005),
written out level by level as the source prints them, once for the storage
by potentiation and once for each later attempt of the word. The equilibrium
that the page starts from is checked against the rate equations, Eqs. 4 to 6.
The values for the Kim and Fanselow (1992) row of Table 1 of McClelland,
McNaughton and O'Reilly (1995) are recomputed in exact rational arithmetic
from the daily differences of Eqs. 3 and 5 and the readout of Eqs. 6 to 9.
Each expected value written in a QVR test must appear verbatim in the
literate module.
"""

from fractions import Fraction
from pathlib import Path

import pytest

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "consolidation.qvr.md"
LEVELS = 4


class Cascade:
    """The parameters of a cascade of four levels in the notation of Fusi et al.

    Parameters
    ----------
    potentiation : Fraction
        The fraction f+ of attempts that potentiate.
    x : Fraction
        The ratio of successive switch probabilities.

    Attributes
    ----------
    f_plus, f_minus : Fraction
        The fractions of potentiating and depressing attempts.
    q : list[Fraction]
        The switch probabilities q_1 to q_n.
    p_plus, p_minus : list[Fraction]
        The deepening probabilities p_1 to p_(n-1) of each cascade.
    """

    def __init__(self, potentiation: Fraction, x: Fraction) -> None:
        self.f_plus = potentiation
        self.f_minus = 1 - potentiation
        self.q = [x ** (i - 1) for i in range(1, LEVELS)] + [x ** (LEVELS - 1) / (1 - x)]
        self.p_plus = [self.f_minus * x**i / (self.f_plus * (1 - x)) for i in range(1, LEVELS)]
        self.p_minus = [self.f_plus * x**i / (self.f_minus * (1 - x)) for i in range(1, LEVELS)]


def jump(cascade: Cascade, weak: list[Fraction], strong: list[Fraction], potentiate: bool) -> tuple[list[Fraction], list[Fraction]]:
    """Apply Eqs. 7 to 9 (potentiation) or Eqs. 10 to 12 (depression).

    Parameters
    ----------
    cascade : Cascade
        The cascade's parameters.
    weak : list[Fraction]
        The occupancies F-_1 to F-_n.
    strong : list[Fraction]
        The occupancies F+_1 to F+_n.
    potentiate : bool
        Whether the synapses are potentiated.

    Returns
    -------
    tuple[list[Fraction], list[Fraction]]
        The weak and strong occupancies after the jump.
    """
    own, other = (strong, weak) if potentiate else (weak, strong)
    p = cascade.p_plus if potentiate else cascade.p_minus
    q = cascade.q
    gained = list(own)
    gained[0] = own[0] + sum(q[j] * other[j] for j in range(LEVELS)) - p[0] * own[0]
    for i in range(1, LEVELS - 1):
        gained[i] = own[i] + p[i - 1] * own[i - 1] - p[i] * own[i]
    gained[LEVELS - 1] = own[LEVELS - 1] + p[LEVELS - 2] * own[LEVELS - 2]
    lost = [other[i] - q[i] * other[i] for i in range(LEVELS)]
    return (lost, gained) if potentiate else (gained, lost)


def rates(cascade: Cascade, weak: list[Fraction], strong: list[Fraction]) -> list[Fraction]:
    """Return the right sides of Eqs. 4 to 6 divided by r, weak levels first.

    Parameters
    ----------
    cascade : Cascade
        The cascade's parameters.
    weak : list[Fraction]
        The occupancies F-_1 to F-_n.
    strong : list[Fraction]
        The occupancies F+_1 to F+_n.

    Returns
    -------
    list[Fraction]
        dF-_1/dt to dF-_n/dt, then dF+_1/dt to dF+_n/dt, each divided by r.
    """
    out = []
    for own, other, f_own, f_other, p in (
        (weak, strong, cascade.f_minus, cascade.f_plus, cascade.p_minus),
        (strong, weak, cascade.f_plus, cascade.f_minus, cascade.p_plus),
    ):
        q = cascade.q
        out.append(f_own * sum(q[j] * other[j] for j in range(LEVELS)) - (f_own * p[0] + f_other * q[0]) * own[0])
        for i in range(1, LEVELS - 1):
            out.append(f_own * p[i - 1] * own[i - 1] - (f_own * p[i] + f_other * q[i]) * own[i])
        out.append(f_own * p[LEVELS - 2] * own[LEVELS - 2] - f_other * q[LEVELS - 1] * own[LEVELS - 1])
    return out


def stated(call: str) -> list[Fraction]:
    """Return the vector that the module's single test line for a call states.

    Parameters
    ----------
    call : str
        The expression on the left of ``==``.

    Returns
    -------
    list[Fraction]
        The stated entries.
    """
    lines = [line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()]
    matches = [line for line in lines if line.startswith(f"expect {call} == ")]
    assert len(matches) == 1, call
    literal = matches[0].split(" == ")[1].split(" within ")[0]
    return [Fraction(entry.strip()) for entry in literal.strip("[]").split(",")]


CASCADES = {
    "Uncompensated": Cascade(Fraction(1, 2), Fraction(1, 2)),
    "Compensated": Cascade(Fraction(3, 5), Fraction(1, 3)),
}


@pytest.mark.parametrize("name", list(CASCADES))
def test_occupancies_after_storage_and_attempts(name: str) -> None:
    """Storage by potentiation, then the attempts -, +, -, -, +, from equilibrium.

    Parameters
    ----------
    name : str
        The cascade's module name on the page.

    Raises
    ------
    AssertionError
        If the starting occupancies are not an equilibrium of Eqs. 4 to 6, or
        a stated occupancy is farther than one part in 10^15 from the jumps.
    """
    cascade = CASCADES[name]
    weak = [cascade.f_minus / LEVELS] * LEVELS
    strong = [cascade.f_plus / LEVELS] * LEVELS
    assert all(rate == 0 for rate in rates(cascade, weak, strong))
    for potentiate in (True, False, True, False, False, True):
        weak, strong = jump(cascade, weak, strong, potentiate)
    assert sum(weak) + sum(strong) == 1
    for value, literal in zip(weak + strong, stated(f"occupancies({name})"), strict=True):
        assert abs(value - literal) <= Fraction(1, 10**15), (name, value, literal)


def strengths(lesion: int, delay: int, intact: bool) -> tuple[Fraction, Fraction]:
    """Return the hippocampal and cortical strengths at test for the Kim and Fanselow row.

    Parameters
    ----------
    lesion : int
        The day of the lesion or sham operation.
    delay : int
        The days from surgery to test.
    intact : bool
        Whether the operation was a sham.

    Returns
    -------
    tuple[Fraction, Fraction]
        S_h and S_c at test, by daily steps of Eqs. 3 and 5.
    """
    decay, consolidation, cortical_decay = Fraction("0.05"), Fraction("0.04"), Fraction("0.011")
    h, s = Fraction("0.8"), Fraction("0.03")
    for _ in range(lesion):
        h, s = h - decay * h, s + consolidation * h * (1 - s) - cortical_decay * s
    if not intact:
        h = Fraction(0)
    for _ in range(delay):
        h, s = h - decay * h, s + consolidation * h * (1 - s) - cortical_decay * s
    return h, s


@pytest.mark.parametrize("sham", [False, True])
def test_kim_and_fanselow_row(sham: bool) -> None:
    """Lesions on days 1, 7, 14 and 28 and a test seven days after surgery.

    The readout is Eq. 9 with R_h = R_c = 1 and b_p = 0, which is Eq. 8.

    Parameters
    ----------
    sham : bool
        Whether the curve is the sham-operated one.

    Raises
    ------
    AssertionError
        If a stated cortical strength or freezing probability is farther than
        one part in 10^15 from the recurrence.
    """
    held = [strengths(day, 7, sham) for day in (1, 7, 14, 28)]
    flag = "true" if sham else "false"
    for (h, s), literal in zip(held, stated(f"cortex_curve({flag})"), strict=True):
        assert abs(s - literal) <= Fraction(1, 10**15)
    for (h, s), literal in zip(held, stated(f"freezing_curve({flag})"), strict=True):
        assert abs(h + (1 - h) * s - literal) <= Fraction(1, 10**15)
