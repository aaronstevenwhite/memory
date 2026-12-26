---
title: Structured responses in cued recall
description: An encoder for ordered cues and a bounded structural decoder that samples or scores recall responses.
---

A model of recall must assign probabilities to responses that have structure. A cued recall task can record an omission, a single item, or a pair of items in the reported order, and a pair given in reverse order is a different response. This example uses an alphabet of two items so that the full response law can be checked by enumeration.

The encoder folds each cue into a vector. When it reaches a pair it weights the second item twice as heavily as the first, so the representation distinguishes the two orders whenever the item codes differ. The decoder gives a conditional distribution over responses as a function of that vector. Its depth bound admits all seven responses: the omission, two single items, and four ordered pairs, which include the two repetitions. Both `recall` and `score` use the same law over this set.

The following block declares the response syntax, the encoder and the decoder, and exports `recall`, which samples a response through the `random` effect, and `score`, which is pure and returns the log probability of a given response.

```qvr
export syntax Response
    sorts
        Recall : object [dim=4]
        Word : object [dim=4]
        Name : data [dim=4, vocab=["a", "b"]]
    constructors
        Omission : Recall
        Item : Name -> Recall
        Ordered : Word, Word -> Recall
        Token : Name -> Word

encoder Encode : Response
    op Ordered(first, second) |-> first + 2.0 * second

decoder Decode : Response [depth=1, max_candidates=7]
    body |-> recursive

export instance random : Random

export define recall(cue : Response.Recall) : Response.Recall !{random} =
    let code <- Encode(cue)
    let law <- Decode.law(code)
    perform random.sample[Response.Recall](site("recall"), law)

export define score(cue : Response.Recall, response : Response.Recall) : LogWeight !{} =
    let code <- Encode(cue)
    let law <- Decode.law(code)
    return log_prob(law, response)
```

The example uses the initial parameters of the encoder and decoder, so the probabilities it produces are not estimates. The host-side check in `checks/test_structured_recall.py` verifies that the decoder's support is exactly the seven responses, that the codes of a pair and of its reversal differ by the difference of the item codes, and that the seven masses are finite and sum to one. It also compares `score` with the generated law for one cue, and it draws one sample through the [reference machine](https://quivers.dev/reference/qvr/execution-and-tooling/) of Quivers and compares its score with the decoder's log probability. The floating-point comparisons use the default tolerances of `torch.testing.assert_close`.

A fitted account would also have to explain how the cue representation depends on the studied items and on the interval before recall.

## A recall trial from Python

The reference machine uses double precision for host calls with symbolic arguments, so the encoder and decoder must be initialized with the same dtype before the example is loaded. The following Python session, run from the package's directory, sets that dtype, loads the module, draws one response to an ordered cue, and scores it.

```python
from pathlib import Path

import torch

from quivers.dsl import load
from quivers.structural.signature import Term

previous_dtype = torch.get_default_dtype()
try:
    torch.set_default_dtype(torch.float64)
    model = load(Path("src/memory_examples/structured_recall.qvr.md"))
    cue = Term(op="Ordered", args=(Term(op="Token", args=("a",)), Term(op="Token", args=("b",))))
    response = model.run("recall", cue, seed=481).value
    log_probability = model.run("score", cue, response).value
finally:
    torch.set_default_dtype(previous_dtype)
```
