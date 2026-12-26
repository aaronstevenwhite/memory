"""Derive the expected outcomes of the TCM-DR searches by iterating the context.

The encoding of Paron, Paron and Kahana (2025) is recomputed in 50-digit
decimal arithmetic, and each search iterates the context itself, not the features, under the
response rule of their Table 1: convergence once the sharpened features move
less than .001 in L1, a report at convergence if the largest feature exceeds
.8 and an omission otherwise, an early report if the largest feature exceeds
.999 before convergence, and an omission at the page's deadline of 40
updates. Each expected outcome written in a QVR test must appear verbatim in
the literate module, and every threshold must be passed with a margin that
double precision cannot erase.
"""

from decimal import Decimal, getcontext
from pathlib import Path

import pytest

getcontext().prec = 50

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "episodic.qvr.md"
ZETA = Decimal("0.3")
GAINS = (Decimal(2), Decimal("1.5"), Decimal("1.25"), Decimal(1))
CONVERGENCE = Decimal("0.001")
AT_CONVERGENCE = Decimal("0.8")
EARLY = Decimal("0.999")
DEADLINE = 40
MARGIN = Decimal("1e-6")

Matrix = list[list[Decimal]]
Vector = list[Decimal]


def apply(matrix: Matrix, vector: Vector) -> Vector:
    """Return the product of a matrix and a vector.

    Parameters
    ----------
    matrix : Matrix
        The rows of the matrix.
    vector : Vector
        The vector.

    Returns
    -------
    Vector
        The product.
    """
    return [sum((row[j] * vector[j] for j in range(len(vector))), Decimal(0)) for row in matrix]


def forward(m: Matrix) -> Matrix:
    """Return C = M D_col^-1.

    Parameters
    ----------
    m : Matrix
        The association matrix, a row per context feature.

    Returns
    -------
    Matrix
        Each column of M divided by its sum.
    """
    columns = [sum((m[r][j] for r in range(4)), Decimal(0)) for j in range(4)]
    return [[m[r][j] / columns[j] for j in range(4)] for r in range(4)]


def backward(m: Matrix) -> Matrix:
    """Return B = M^T D_row^-1.

    Parameters
    ----------
    m : Matrix
        The association matrix, a row per context feature.

    Returns
    -------
    Matrix
        The transpose of M with each context feature's row divided by its sum.
    """
    rows = [sum(m[r], Decimal(0)) for r in range(4)]
    return [[m[r][j] / rows[r] for r in range(4)] for j in range(4)]


def encoded() -> tuple[Vector, Matrix]:
    """Encode the four items with convex drift and primacy-weighted binding.

    Returns
    -------
    tuple[Vector, Matrix]
        The context at the end of the list and the association matrix.
    """
    m = [[Decimal(1) if r == j else Decimal("0.1") for j in range(4)] for r in range(4)]
    context = [Decimal("0.25")] * 4
    for item in range(4):
        indicator = [Decimal(1) if k == item else Decimal(0) for k in range(4)]
        read = apply(forward(m), indicator)
        context = [(1 - ZETA) * context[r] + ZETA * read[r] for r in range(4)]
        m = [[m[r][j] + GAINS[item] * context[r] * indicator[j] for j in range(4)] for r in range(4)]
    return context, m


def sharpen(features: Vector, eta: Decimal) -> Vector:
    """Return F(h) = h^eta / sum(h^eta).

    Parameters
    ----------
    features : Vector
        The unsharpened features.
    eta : Decimal
        The power of competitive retrieval.

    Returns
    -------
    Vector
        The sharpened features.
    """
    powered = [value**eta for value in features]
    total = sum(powered, Decimal(0))
    return [value / total for value in powered]


def search(start: int, eta: int) -> list[Decimal]:
    """Iterate the context and return the outcome vector the page states.

    Parameters
    ----------
    start : int
        0 for the end-of-list context, 1 for the context (.1, .2, .5, .2).
    eta : int
        The power of competitive retrieval.

    Returns
    -------
    list[Decimal]
        One for the reported item and zero elsewhere, then the number of
        updates and the largest sharpened feature when the search stopped.

    Raises
    ------
    AssertionError
        If a threshold is met or missed by less than the margin.
    """
    context, m = encoded()
    if start == 1:
        context = [Decimal(value) for value in ("0.1", "0.2", "0.5", "0.2")]
    reads, back = forward(m), backward(m)
    last: Vector | None = None
    for k in range(DEADLINE + 1):
        features = sharpen(apply(back, context), Decimal(eta))
        top = max(features)
        best = features.index(top)
        for threshold in (AT_CONVERGENCE, EARLY):
            assert abs(top - threshold) > MARGIN, (start, eta, k, threshold)
        reported = None
        if last is not None:
            change = sum((abs(a - b) for a, b in zip(features, last, strict=True)), Decimal(0))
            assert abs(change - CONVERGENCE) > MARGIN, (start, eta, k)
            if change < CONVERGENCE:
                reported = best if top > AT_CONVERGENCE else -1
        if reported is None and top > EARLY:
            reported = best
        if reported is None and k == DEADLINE:
            reported = -1
        if reported is not None:
            items = [Decimal(1) if i == reported else Decimal(0) for i in range(4)]
            return items + [Decimal(k), top]
        moved = apply(reads, features)
        context = [(1 - ZETA) * context[r] + ZETA * moved[r] for r in range(4)]
        last = features
    raise AssertionError("the deadline ends every search")


def stated(call: str) -> list[Decimal]:
    """Return the vector that the module's single test line for a call states.

    Parameters
    ----------
    call : str
        The expression on the left of ``==``.

    Returns
    -------
    list[Decimal]
        The stated entries.
    """
    lines = [line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()]
    matches = [line for line in lines if line.startswith(f"expect {call} == ")]
    assert len(matches) == 1, call
    literal = matches[0].split(" == ")[1].split(" within ")[0]
    return [Decimal(entry.strip()) for entry in literal.strip("[]").split(",")]


@pytest.mark.parametrize(("start", "eta"), [(0, 5), (1, 5), (0, 4), (1, 8), (0, 20), (1, 20)])
def test_search_outcome(start: int, eta: int) -> None:
    """Compare a stated outcome with the iteration of the context.

    Parameters
    ----------
    start : int
        The starting context.
    eta : int
        The power of competitive retrieval.

    Raises
    ------
    AssertionError
        If an entry differs from the iteration by more than one part in 10^16.
    """
    expected = search(start, eta)
    for value, literal in zip(expected, stated(f"outcome(FeatureSpace, {start}, {eta}.0)"), strict=True):
        assert abs(value - literal) <= Decimal("1e-16"), (start, eta, value, literal)


@pytest.mark.parametrize(("start", "eta"), [(0, 4), (1, 8)])
def test_omissions_are_stated(start: int, eta: int) -> None:
    """Require the page to state the omission of each search that omits.

    Parameters
    ----------
    start : int
        The starting context.
    eta : int
        The power of competitive retrieval.

    Raises
    ------
    AssertionError
        If the search reports an item or the page does not state the omission.
    """
    assert search(start, eta)[:4] == [0, 0, 0, 0]
    lines = {line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()}
    assert f"expect omitted(FeatureSpace, {start}, {eta}.0)" in lines
