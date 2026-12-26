"""Check that the authored recall scorer uses the complete, ordered support."""

from pathlib import Path

import torch

from quivers.dsl import load
from quivers.program import Program
from quivers.qiec.evaluator import RuntimeConstructor
from quivers.qiec.structured_sampleables import FiniteSampleable
from quivers.structural.decoder import Decoder
from quivers.structural.encoder import Encoder
from quivers.structural.runtime import FiniteDecoderSupport
from quivers.structural.signature import Term


def test_structured_recall() -> None:
    """Load the example in double precision and check its recall law.

    Raises
    ------
    AssertionError
        If the support, the codes, the masses or the scores disagree.
    """
    path = Path(__file__).resolve().parents[1] / "src/memory_examples/structured_recall.qvr.md"
    default_dtype = torch.get_default_dtype()
    try:
        torch.set_default_dtype(torch.float64)
        check_recall(path)
    finally:
        torch.set_default_dtype(default_dtype)


def coder(program: Program, table: str, name: str) -> Encoder | Decoder:
    """Return a declared encoder or decoder of a loaded program.

    Parameters
    ----------
    program : Program
        The loaded program.
    table : str
        ``"encoders"`` or ``"decoders"``.
    name : str
        The declared name.

    Returns
    -------
    Encoder | Decoder
        The declared module.

    Raises
    ------
    AssertionError
        If the program has no such table, or the name is not an encoder or
        decoder in it.
    """
    declared = program.encoders if table == "encoders" else program.decoders
    assert isinstance(declared, dict), (table, type(declared))
    found = declared.get(name)
    assert isinstance(found, (Encoder, Decoder)), (table, name, type(found))
    return found


def law_of(program: Program, code: torch.Tensor) -> FiniteSampleable:
    """Return the law that the decoder generates from a code.

    Parameters
    ----------
    program : Program
        The loaded program.
    code : torch.Tensor
        The code of a cue.

    Returns
    -------
    FiniteSampleable
        The law ``Decode.law`` returns.

    Raises
    ------
    AssertionError
        If the value is not a finite law.
    """
    law = program.run("Decode.law", code).value
    assert isinstance(law, FiniteSampleable), type(law)
    return law


def check_recall(path: Path) -> None:
    """Check the support, the codes, the masses and the scores of the example.

    The decoder's support must be exactly the omission, the two items and
    the four ordered pairs; a pair and its reversal must differ in code by
    the difference of the item codes; the seven masses must be finite and
    sum to one; `score` must give the generated law's mass of each
    response; and a drawn response must be scored by the decoder's log
    probability.

    Parameters
    ----------
    path : Path
        The literate module of the example.

    Raises
    ------
    AssertionError
        If any of the conditions fails.
    """
    program = load(path, roots=(path.parents[1],))
    encoder = coder(program, "encoders", "Encode")
    decoder = coder(program, "decoders", "Decode")
    assert isinstance(encoder, Encoder) and isinstance(decoder, Decoder)
    first = Term(op="Token", args=("a",))
    second = Term(op="Token", args=("b",))
    order = Term(op="Ordered", args=(first, second))
    reversal = Term(op="Ordered", args=(second, first))
    expected = (
        {Term(op="Omission", args=())}
        | {Term(op="Item", args=(name,)) for name in ("a", "b")}
        | {
            Term(op="Ordered", args=(left, right))
            for left in (first, second)
            for right in (first, second)
        }
    )

    support = FiniteDecoderSupport.complete(decoder, sort="Recall", max_candidates=7)
    assert set(support.candidates) == expected
    code = encoder(order)
    torch.testing.assert_close(code - encoder(reversal), encoder(second) - encoder(first))

    law = law_of(program, code)
    points_and_masses = tuple(law.weighted_support())
    assert len(points_and_masses) == 7
    joint = torch.stack([mass for _, mass in points_and_masses])
    assert torch.isfinite(joint).all()
    torch.testing.assert_close(joint.exp().sum(), code.new_ones(()))

    cue = points_and_masses[0][0]
    assert isinstance(cue, RuntimeConstructor), type(cue)
    cue_code = program.run("Encode", cue).value
    assert isinstance(cue_code, torch.Tensor), type(cue_code)
    cue_law = law_of(program, cue_code)
    for response, expected_mass in cue_law.weighted_support():
        assert isinstance(response, RuntimeConstructor), type(response)
        mass = program.run("score", cue, response).value
        torch.testing.assert_close(mass, expected_mass)

    omitted = Term(op="Omission", args=())
    drawn = program.run("recall", omitted, seed=481).value
    assert isinstance(drawn, Term), type(drawn)
    assert drawn in expected
    observed = program.run("score", omitted, drawn).value
    omission_code = encoder(omitted)
    torch.testing.assert_close(observed, decoder.log_prob(drawn, omission_code, sort="Recall"))
