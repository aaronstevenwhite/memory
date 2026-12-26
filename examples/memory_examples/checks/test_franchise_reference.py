"""Derive the prior law of the sticky franchise of the motor example independently.

The law is recomputed by recursive enumeration of the three draws of each
customer, the table, the considered context and the override, in exact
rational arithmetic, with the tables kept as lists, not in the fixed-width
record of the example. The law that the example's test states must agree
with it to within the test's tolerance at each of the 64 sequences.
"""

from fractions import Fraction
from pathlib import Path

import didactic.api as dx

SOURCE = Path(__file__).resolve().parents[1] / "src" / "memory_examples" / "motor.qvr.md"

ALPHA = Fraction(1)
KAPPA = Fraction(2)
GAMMA = Fraction(1, 2)


class Table(dx.Model):
    """One occupied table of a restaurant.

    Attributes
    ----------
    count : int
        The number of customers seated at it.
    dish : int
        The context it serves.
    """

    count: int
    dish: int


class Restaurant(dx.Model):
    """The occupied tables of one restaurant, in order of opening.

    Attributes
    ----------
    tables : tuple[Table, ...]
        The tables.
    """

    tables: tuple[Table, ...]


class Tables(dx.Model):
    """The state of the franchise between customers.

    Attributes
    ----------
    restaurants : tuple[Restaurant, ...]
        The restaurant of each context.
    considered : tuple[int, ...]
        The number of tables that considered each label so far.
    current : int
        The current context.
    history : tuple[int, ...]
        The contexts served so far.
    """

    restaurants: tuple[Restaurant, ...]
    considered: tuple[int, ...]
    current: int
    history: tuple[int, ...]


def served(state: Tables, context: int, tables: tuple[Table, ...], considered: tuple[int, ...]) -> Tables:
    """Return the state after a customer is served a context.

    Parameters
    ----------
    state : Tables
        The state before the customer.
    context : int
        The context served.
    tables : tuple[Table, ...]
        The tables of the current restaurant after the customer is seated.
    considered : tuple[int, ...]
        The considered counts after the customer.

    Returns
    -------
    Tables
        The new state.
    """
    restaurants = tuple(
        Restaurant(tables=tables) if r == state.current else state.restaurants[r] for r in range(len(state.restaurants))
    )
    return Tables(restaurants=restaurants, considered=considered, current=context, history=state.history + (context,))


def enumerate_law(state: Tables, remaining: int, mass: Fraction, law: dict[tuple[int, ...], Fraction]) -> None:
    """Add the mass of every continuation of a state to the law of sequences.

    Parameters
    ----------
    state : Tables
        The state before the next customer.
    remaining : int
        The number of customers still to come.
    mass : Fraction
        The probability of the state.
    law : dict[tuple[int, ...], Fraction]
        The law of complete sequences, updated in place.
    """
    if remaining == 0:
        law[state.history] = law.get(state.history, Fraction(0)) + mass
        return
    tables = state.restaurants[state.current].tables
    total = sum(table.count for table in tables) + ALPHA + KAPPA
    for index, table in enumerate(tables):
        seated = tables[:index] + (Table(count=table.count + 1, dish=table.dish),) + tables[index + 1:]
        enumerate_law(served(state, table.dish, seated, state.considered), remaining - 1, mass * table.count / total, law)
    opened = mass * (ALPHA + KAPPA) / total
    menu_total = sum(state.considered) + GAMMA
    labels = len(state.considered)
    for label in range(labels + 1):
        weight = GAMMA if label == labels else Fraction(state.considered[label])
        if weight == 0:
            continue
        considered = state.considered + (0,) if label == labels else state.considered
        considered = tuple(c + 1 if i == label else c for i, c in enumerate(considered))
        for overridden, chance in ((False, ALPHA / (ALPHA + KAPPA)), (True, KAPPA / (ALPHA + KAPPA))):
            context = state.current if overridden else label
            grown = considered + (0,) * max(0, context + 1 - len(considered))
            restaurants = state.restaurants + (Restaurant(tables=()),) * max(0, context + 1 - len(state.restaurants))
            base = Tables(restaurants=restaurants, considered=grown, current=state.current, history=state.history)
            seated = tables + (Table(count=1, dish=context),)
            enumerate_law(served(base, context, seated, grown), remaining - 1, opened * weight / menu_total * chance, law)


def prior() -> list[Fraction]:
    """Return the prior law of the 64 sequences of three contexts.

    Returns
    -------
    list[Fraction]
        The probability of each sequence, indexed by 16 a + 4 b + c.
    """
    start = Tables(restaurants=(Restaurant(tables=()),), considered=(0,), current=0, history=())
    law: dict[tuple[int, ...], Fraction] = {}
    enumerate_law(start, 3, Fraction(1), law)
    vector = [Fraction(0)] * 64
    for (a, b, c), mass in law.items():
        vector[16 * a + 4 * b + c] += mass
    assert sum(vector) == 1
    return vector


def stated() -> list[str]:
    """Return the 64 values that the example's test states.

    Returns
    -------
    list[str]
        The stated values in order.

    Raises
    ------
    AssertionError
        If the module states the law on no line, or on more than one.
    """
    lines = [line.strip() for line in SOURCE.read_text(encoding="utf-8").splitlines()]
    found = [line for line in lines if line.startswith("expect prior() == [")]
    assert len(found) == 1, len(found)
    body = found[0][len("expect prior() == ["):found[0].index("] within")]
    return [value.strip() for value in body.split(",")]


def test_franchise_prior() -> None:
    """Check the stated franchise prior against the enumeration.

    Raises
    ------
    AssertionError
        If a stated value differs from the exact law by more than 1e-12.
    """
    values = stated()
    exact = prior()
    assert len(values) == 64
    for value, mass in zip(values, exact):
        assert abs(Fraction(value) - mass) <= Fraction(1, 10**12), (value, float(mass))
