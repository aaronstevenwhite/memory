"""Check that the members of each declared family describe one law.

`memory_mechanisms.choice` declares `Ordinal` and `memory_mechanisms.rehearsal`
declares `Displaced` for each buffer. Quivers' generated consistency checks
compare the sampler's draws with the mass function and sum the mass to one,
at several parameter points, so a sampler or a mass function that drifts from
the other fails here.
"""

from pathlib import Path

import pytest

from quivers.continuous.declared_checks import check_declared_family
from quivers.dsl import load

SOURCE = Path(__file__).resolve().parents[1] / "src"


@pytest.mark.parametrize(
    "point",
    [
        {"location": 0.5, "spread": 1.0},
        {"location": -0.25, "spread": 0.5},
        {"location": 1.5, "spread": 2.0},
    ],
)
def test_ordinal_members_agree(point: dict[str, float]) -> None:
    """Check `Ordinal` against criteria 0 and 1 at one parameter point.

    Parameters
    ----------
    point : dict[str, float]
        The location and spread of the evidence.

    Raises
    ------
    quivers.continuous.declared_checks.DeclarationCheckError
        If the mass does not sum to one or the draws depart from the mass.
    """
    program = load(SOURCE / "memory_mechanisms" / "choice.qvr.md", roots=(SOURCE,))
    report = check_declared_family(program.qiec, "Ordinal", {**point, "criteria": [0.0, 1.0]})
    report.raise_for_failures()


@pytest.mark.parametrize(
    ("buffer", "fields"),
    [("Uniform", {}), ("Ranked", {"delta": 0.38})],
)
def test_displaced_members_agree(buffer: str, fields: dict[str, float]) -> None:
    """Check the mass and sampler with a spare position beyond the residents.

    Parameters
    ----------
    buffer : str
        The buffer whose distribution to check.
    fields : dict[str, float]
        The buffer parameters specific to the rule.
    """
    program = load(SOURCE / "memory_mechanisms" / "rehearsal.qvr.md", roots=(SOURCE,))
    report = check_declared_family(
        program.qiec,
        f"memory_mechanisms.rehearsal.{buffer}:Displaced",
        {"p": {"capacity": 3, "admission": 0.39, **fields}, "occupied": 3},
        static_arguments=(4,),
    )
    report.raise_for_failures()
