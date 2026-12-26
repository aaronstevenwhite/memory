"""Derive the record masses of the semantic random walks independently.

The walks of Abbott, Austerweil and Griffiths (2015) are enumerated path by
path in exact rational arithmetic (Eqs. 3, 4 and 6), and each path is
grouped by its record of first hits. Node 0 is the cue, nodes 1 to 4 are
eligible responses and node 5 is an ineligible associate; ``L[i][j]``
counts how often i was given as an associate of j. A walk starts at the
cue and runs five steps; a jumping walk returns to the cue with
probability rho. The cluster walk has six items in the clusters {0, 1} and
{2, 3, 4, 5}, leaves its cluster with probability 1/4, and starts at item
0, which is eligible later. Every mass that the example's tests state
must agree with the enumeration to within the stated tolerance.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path

import pytest

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "semantic.qvr.md"

ASSOCIATES = {
    0: {1: 3, 2: 2, 3: 1, 5: 1},
    1: {0: 1, 2: 4, 5: 2},
    2: {1: 3, 0: 1, 5: 1},
    3: {4: 3, 0: 2, 1: 1},
    4: {3: 4, 5: 1},
    5: {1: 2, 2: 2, 0: 1},
}

NETWORK_RECORDS = [
    "n1 n2 none n3 n4",
    "n1 none none n2 none",
    "n3 n4 none n1 n2",
    "none n1 n2 none none",
    "n2 n1 none none none",
    "none none none none none",
]

CLUSTER_RECORDS = [
    "n1 n0 none n2 n3",
    "n2 n3 n4 n5 n0",
    "n2 n3 none n4 none",
    "n3 none n1 n0 n2",
    "n1 n2 n3 n4 n5",
    "n2 n0 n1 n3 n4",
]


def counts() -> list[list[int]]:
    """Return the associate counts of the network fixture.

    Returns
    -------
    list[list[int]]
        ``L[i][j]``, how often i was given as an associate of j.
    """
    table = [[0] * 6 for _ in range(6)]
    for j, row in ASSOCIATES.items():
        for i, k in row.items():
            table[i][j] = k
    return table


def columns(weighted: bool) -> list[list[Fraction]]:
    """Return the column-stochastic transition matrix of the network.

    Parameters
    ----------
    weighted : bool
        Whether a step follows the associate counts or each associate equally.

    Returns
    -------
    list[list[Fraction]]
        ``M[i][j]``, the probability of a step from j to i.
    """
    table = counts()
    matrix = [[Fraction(0)] * 6 for _ in range(6)]
    for j in range(6):
        w = [Fraction(table[i][j]) if weighted else Fraction(int(table[i][j] > 0)) for i in range(6)]
        z = sum(w)
        for i in range(6):
            matrix[i][j] = w[i] / z
    return matrix


def jumping(matrix: list[list[Fraction]], rho: Fraction, cue: int) -> list[list[Fraction]]:
    """Return the kernel of a walk that jumps back to the cue with probability rho.

    Parameters
    ----------
    matrix : list[list[Fraction]]
        The column-stochastic steps of the walk.
    rho : Fraction
        The probability of a jump.
    cue : int
        The node jumped to.

    Returns
    -------
    list[list[Fraction]]
        The column-stochastic kernel.
    """
    n = len(matrix)
    return [[rho * matrix[i][cue] + (1 - rho) * matrix[i][j] for j in range(n)] for i in range(n)]


def clusters() -> list[list[Fraction]]:
    """Return the kernel of the cluster walk (Eq. 6).

    Returns
    -------
    list[list[Fraction]]
        The column-stochastic kernel over six items.
    """
    n, leave = 6, Fraction(1, 4)
    cluster = [0, 0, 1, 1, 1, 1]
    matrix = [[Fraction(0)] * n for _ in range(n)]
    for j in range(n):
        same = sum(1 for i in range(n) if i != j and cluster[i] == cluster[j])
        for i in range(n):
            if i != j:
                matrix[i][j] = (1 - leave) / same if cluster[i] == cluster[j] else leave / (n - same - 1)
    return matrix


def records(kernel: list[list[Fraction]], start: int, eligible: set[int]) -> dict[str, Fraction]:
    """Return the law of the record of first hits of a five-step walk.

    Parameters
    ----------
    kernel : list[list[Fraction]]
        The column-stochastic kernel.
    start : int
        The node the walk starts at.
    eligible : set[int]
        The nodes that count as responses.

    Returns
    -------
    dict[str, Fraction]
        The mass of each record, written as the example writes it.

    Raises
    ------
    AssertionError
        If the law does not have total mass one.
    """
    law: dict[str, Fraction] = {}
    for path in product(range(len(kernel)), repeat=5):
        mass, previous, seen, record = Fraction(1), start, set(), []
        for node in path:
            mass *= kernel[node][previous]
            if mass == 0:
                break
            if node in eligible and node not in seen:
                seen.add(node)
                record.append(f"n{node}")
            else:
                record.append("none")
            previous = node
        if mass:
            key = " ".join(record)
            law[key] = law.get(key, Fraction(0)) + mass
    assert sum(law.values()) == 1
    return law


def stated(call: str) -> tuple[list[float], float]:
    """Return the vector and tolerance that a test of the example states for a call.

    Parameters
    ----------
    call : str
        The expression on the left of ``==``.

    Returns
    -------
    tuple[list[float], float]
        The stated entries and the tolerance.

    Raises
    ------
    AssertionError
        If the module states the call on no line, or on more than one.
    """
    lines = [line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()]
    found = [line for line in lines if line.startswith(f"expect {call} == ")]
    assert len(found) == 1, (call, len(found))
    values, tolerance = found[0][len(f"expect {call} == "):].split(" within ")
    return [float(v) for v in values.strip("[]").split(",")], float(tolerance)


@pytest.mark.parametrize(
    ("network", "weighted", "rho", "jump"),
    [
        ("Uniform", False, "0.0", Fraction(0)),
        ("Uniform", False, "0.2", Fraction(1, 5)),
        ("Weighted", True, "0.0", Fraction(0)),
        ("Weighted", True, "0.2", Fraction(1, 5)),
    ],
)
def test_network_masses(network: str, weighted: bool, rho: str, jump: Fraction) -> None:
    """Check the stated record masses of one network walk.

    Parameters
    ----------
    network : str
        The name of the network module in the example.
    weighted : bool
        Whether its steps follow the associate counts.
    rho : str
        The jump probability as the example writes it.
    jump : Fraction
        The same probability, exactly.

    Raises
    ------
    AssertionError
        If a stated mass differs from the enumeration by more than its tolerance.
    """
    law = records(jumping(columns(weighted), jump, 0), 0, {1, 2, 3, 4})
    values, tolerance = stated(f"network_masses({network}, {rho})")
    assert len(values) == len(NETWORK_RECORDS)
    for record, value in zip(NETWORK_RECORDS, values):
        assert abs(value - float(law.get(record, Fraction(0)))) <= tolerance, (record, value)


def test_cluster_masses() -> None:
    """Check the stated record masses of the cluster walk.

    Raises
    ------
    AssertionError
        If a stated mass differs from the enumeration by more than its tolerance.
    """
    law = records(clusters(), 0, set(range(6)))
    values, tolerance = stated("cluster_masses()")
    assert len(values) == len(CLUSTER_RECORDS)
    for record, value in zip(CLUSTER_RECORDS, values):
        assert abs(value - float(law.get(record, Fraction(0)))) <= tolerance, (record, value)
