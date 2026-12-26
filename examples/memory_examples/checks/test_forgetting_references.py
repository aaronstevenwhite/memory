"""Recompute the squared deviations of the MCM rows of Table 5 of Murre and Dros (2015).

The savings of the Memory Chain Model at the printed parameters are evaluated
at 40 digits at the retention intervals of Tables 1 to 3, 20 min, 1 h, 9 h,
1, 2, 6 and 31 days, and their squared deviations from the savings of Table 3
are compared with the deviations that Table 5 prints and with the
tolerances that the literate module states. For the Ebbinghaus row, the
check also evaluates the 19 min, 63 min and 8.75 h that the source reports
for his data, and requires that the stated tolerance separates the two.
"""

from decimal import Decimal, getcontext
from pathlib import Path

import pytest

getcontext().prec = 40

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "forgetting.qvr.md"
NOMINAL = (1200, 3600, 32400, 86400, 172800, 518400, 2678400)
REPORTED = (1140, 3780, 31500, 86400, 172800, 518400, 2678400)
ROWS = {
    "Ebbinghaus": (("0.704", "0.000319", "0.000145", "1.79e-7"), (0.582, 0.442, 0.358, 0.337, 0.278, 0.254, 0.211), "0.00469", "0.00001"),
    "Mack": (("0.639", "0.000296", "0.00015", "7.99e-8"), (0.544, 0.432, 0.285, 0.316, 0.365, 0.309, 0.258), "0.00356", "0.0001"),
    "Seitz": (("0.57", "0.000457", "0.000213", "1.22e-7"), (0.442, 0.325, 0.270, 0.270, 0.286, 0.205, 0.201), "0.00276", "0.0001"),
    "Dros": (("0.563", "0.000353", "0.000188", "1.00e-6"), (0.472, 0.373, 0.276, 0.317, 0.230, 0.168, 0.041), "0.00295", "0.0001"),
}


def curve(parameters: tuple[str, str, str, str], times: tuple[int, ...]) -> list[Decimal]:
    """Return the MCM savings at the printed parameters.

    Parameters
    ----------
    parameters : tuple[str, str, str, str]
        mu1, a1, mu2 and a2 as Table 5 prints them, with time in seconds.
    times : tuple[int, ...]
        The retention intervals in seconds.

    Returns
    -------
    list[Decimal]
        $Q(t) = \\mu_1 e^{-a_1 t} + \\mu_1 \\mu_2 (e^{-a_2 t} - e^{-a_1 t}) / (a_1 - a_2)$
        at each interval.
    """
    mu1, a1, mu2, a2 = (Decimal(value) for value in parameters)
    return [mu1 * (-a1 * t).exp() + mu1 * mu2 * ((-a2 * t).exp() - (-a1 * t).exp()) / (a1 - a2) for t in times]


def deviation(parameters: tuple[str, str, str, str], savings: tuple[float, ...], times: tuple[int, ...]) -> Decimal:
    """Return the summed squared deviation of the MCM savings from the data.

    Parameters
    ----------
    parameters : tuple[str, str, str, str]
        mu1, a1, mu2 and a2 as Table 5 prints them, with time in seconds.
    savings : tuple[float, ...]
        The savings of Table 3.
    times : tuple[int, ...]
        The retention intervals in seconds.

    Returns
    -------
    Decimal
        $\\sum_t (Q(t) - Q_{obs}(t))^2$ with
        $Q(t) = \\mu_1 e^{-a_1 t} + \\mu_1 \\mu_2 (e^{-a_2 t} - e^{-a_1 t}) / (a_1 - a_2)$.
    """
    total = Decimal(0)
    for q, observed in zip(curve(parameters, times), savings, strict=True):
        total += (q - Decimal(str(observed))) ** 2
    return total


@pytest.mark.parametrize("study", list(ROWS))
def test_stated_deviation(study: str) -> None:
    """Check the stated line, and the deviation at the nominal intervals against it.

    Parameters
    ----------
    study : str
        The column of Table 5.

    Raises
    ------
    AssertionError
        If the module does not state the printed deviation with the expected
        tolerance, or the deviation at the printed parameters misses it.
    """
    parameters, savings, printed, tolerance = ROWS[study]
    lines = {line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()}
    assert f"expect deviation({study}) == {printed} within {tolerance}" in lines
    assert abs(deviation(parameters, savings, NOMINAL) - Decimal(printed)) <= Decimal(tolerance)


def test_ebbinghaus_tolerance_separates_the_intervals() -> None:
    """At 19 min, 63 min and 8.75 h the Ebbinghaus row misses its printed deviation.

    Raises
    ------
    AssertionError
        If the deviation at the reported intervals falls within five times
        the stated tolerance of the printed value, so that the test could
        not tell the two sets of intervals apart.
    """
    parameters, savings, printed, tolerance = ROWS["Ebbinghaus"]
    gap = deviation(parameters, savings, REPORTED) - Decimal(printed)
    assert gap > 5 * Decimal(tolerance), gap


@pytest.mark.parametrize("study", list(ROWS))
def test_stated_curve(study: str) -> None:
    """Check the curve the module states for a row against the 40-digit savings.

    Parameters
    ----------
    study : str
        The column of Table 5.

    Raises
    ------
    AssertionError
        If the module does not state the row's curve at the seven nominal
        intervals, or a stated value is more than 1e-15 from the savings at
        the printed parameters.
    """
    parameters = ROWS[study][0]
    prefix = f"expect printed_curve({study}) == ["
    stated = [line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines() if line.strip().startswith(prefix)]
    assert len(stated) == 1, stated
    values = [Decimal(value) for value in stated[0][len(prefix):].split("]")[0].split(", ")]
    expected = curve(parameters, NOMINAL)
    assert len(values) == len(expected)
    for value, exact in zip(values, expected, strict=True):
        assert abs(value - exact) <= Decimal("1e-15"), (study, value, exact)
