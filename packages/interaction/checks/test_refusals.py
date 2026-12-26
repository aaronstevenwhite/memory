"""Check that the programs and runs of `interaction` refuse what is not a law.

A step program draws its gate from a `Categorical` law. A gate weight that
is negative, infinite, or part of a law whose total is zero must stop the
run with the program's refusal rather than return a weight; the fixture
package `fixtures` (module `interaction_refusals`) states the zero total
and the infinite weight. A run of the attempts task at a rate above one
gives its failure arc a negative weight, which the relation must refuse.
A record with a symbol outside the response alphabet, or one longer than
the limits of `std.strings` allow, must stop with an error that says so.
The sequential composition, the interruption at a valid probability, the
empty record and a long record within the limits must run.
"""

from functools import cache
from pathlib import Path

import pytest

from quivers.dsl import load
from quivers.program import Program
from quivers.qiec.execution import ExecutionFailure, ExecutionResult, run_named
from quivers.qiec.numbers import NumberDomain
from quivers.qiec.program_runtime import computation_runtime

PACKAGE = Path(__file__).resolve().parents[1]
SOURCE = PACKAGE / "src" / "interaction.qvr.md"
RUNS = PACKAGE / "src" / "interaction" / "runs.qvr.md"
FIXTURES = PACKAGE / "checks" / "fixtures"


@cache
def program(path: Path) -> Program:
    """Load a module once for all the checks that run it.

    Parameters
    ----------
    path : Path
        The module's source file.

    Returns
    -------
    Program
        The compiled module, its imports resolved from the package source and
        the fixtures.
    """
    return load(path, roots=(PACKAGE / "src", FIXTURES))


def run(path: Path, name: str, arguments: tuple[float | int | str, ...]) -> ExecutionResult:
    """Run a computation of a module with the runtime that ``qvr test`` attaches.

    Parameters
    ----------
    path : Path
        The module's source file.
    name : str
        The computation to run.
    arguments : tuple[float | int | str, ...]
        Its arguments.

    Returns
    -------
    ExecutionResult
        The result of the run.

    Raises
    ------
    ExecutionFailure
        If the run stops with an error.
    """
    module = program(path).qiec
    return run_named(
        module,
        name,
        arguments,
        runtime=computation_runtime(module, name),
        record_trace=False,
        numbers=NumberDomain(real="float64"),
    )


def record(successes: int, nothings: int) -> str:
    """Return a record of successes followed by idle steps.

    Parameters
    ----------
    successes : int
        The number of leading ``success`` symbols.
    nothings : int
        The number of ``nothing`` symbols after them.

    Returns
    -------
    str
        The record, symbols separated by spaces.
    """
    return " ".join(["success"] * successes + ["nothing"] * nothings)


@pytest.mark.parametrize("q", [1.5, -0.5])
def test_gate_outside_the_unit_interval_is_refused(q: float) -> None:
    """Run the interruption at a probability outside ``[0, 1]`` and require an error.

    Parameters
    ----------
    q : float
        The probability of the interruption.

    Raises
    ------
    AssertionError
        If the run returns a value.
    """
    with pytest.raises(ExecutionFailure, match="at site 'stopped', Categorical probs .*finite nonnegative number"):
        run(SOURCE, "interruption", (q, 0))


def test_gate_with_zero_total_is_refused() -> None:
    """Run a gate whose weights are both zero and require an error.

    Raises
    ------
    AssertionError
        If the run returns a value.
    """
    with pytest.raises(ExecutionFailure, match=r"at site 'stopped', Categorical probs .*entries sum to 0\.0,"):
        run(FIXTURES / "interaction_refusals.qvr.md", "zero_total_probability", (0,))


def test_gate_with_infinite_weight_is_refused() -> None:
    """Run a gate with an infinite weight and require an error.

    Raises
    ------
    AssertionError
        If the run returns a value.
    """
    with pytest.raises(ExecutionFailure, match="at site 'stopped', Categorical probs .*finite nonnegative number"):
        run(FIXTURES / "interaction_refusals.qvr.md", "infinite_weight_probability", (0,))


@pytest.mark.parametrize("observed", ["success nothing nothing", "failure success nothing", "failure failure failure"])
def test_rate_above_one_is_refused(observed: str) -> None:
    """Run the attempts task at a rate of 3/2 and require the relation's refusal.

    Parameters
    ----------
    observed : str
        The record whose probability is asked.

    Raises
    ------
    AssertionError
        If the run returns a value.
    """
    with pytest.raises(ExecutionFailure, match=r"must be a finite nonnegative real, got -0\.5"):
        run(FIXTURES / "interaction_refusals.qvr.md", "overrated", (observed,))


def test_symbol_outside_the_alphabet_is_refused() -> None:
    """Ask the probability of a record with an unknown symbol and require an error naming it.

    Raises
    ------
    AssertionError
        If the run returns a value or the error does not name the symbol.
    """
    with pytest.raises(ExecutionFailure, match="has a symbol outside .*Response.*: 'bogus'"):
        run(RUNS, "attempts", ("bogus nothing",))


def test_record_beyond_the_limits_is_refused() -> None:
    """Ask the probability of a record of 4000 symbols and require the limits' refusal.

    Raises
    ------
    AssertionError
        If the run returns a value.
    """
    with pytest.raises(ExecutionFailure, match="exceeds its limits"):
        run(RUNS, "attempts", (record(1, 3999),))


@pytest.mark.parametrize(
    ("observed", "probability"),
    [("", 1.0), (record(1, 1999), 0.25)],
)
def test_records_within_the_limits_run(observed: str, probability: float) -> None:
    """Ask the probability of the empty record and of a record of 2000 symbols.

    Parameters
    ----------
    observed : str
        The record.
    probability : float
        Its probability: one for the empty record, the first success for the other.

    Raises
    ------
    AssertionError
        If the probability differs.
    """
    assert float(run(RUNS, "attempts", (observed,)).value) == pytest.approx(probability, abs=1e-15)


def test_valid_interruption_runs() -> None:
    """Run the interruption at ``q = 1/4`` and require its probability.

    Raises
    ------
    AssertionError
        If the probability of the interrupting outcome is not one quarter.
    """
    assert float(run(SOURCE, "interruption", (0.25, 0)).value) == pytest.approx(0.25, abs=1e-15)


def test_sequential_composition_runs() -> None:
    """Run the sequential composition and require the probability of success.

    Raises
    ------
    AssertionError
        If the probability of success is not 5/16.
    """
    assert float(run(SOURCE, "sequential_success", ()).value) == pytest.approx(0.3125, abs=1e-15)
