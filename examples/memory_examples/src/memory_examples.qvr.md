# Memory examples

A memory model is tested against the whole record of an experimental task. The modules of this package each place a model in a task and check the probabilities of its records.

- [Recognition and motor adaptation](memory_examples/experiments.qvr.md) computes the joint probability of two recognition responses to one incompletely stored event, which is $1/4$ for two "old" responses, and the record of an error-clamp experiment that ends on a response.
- [Remembering to act](memory_examples/prospective.qvr.md) computes the twelve response probabilities of a multinomial processing tree for event-based prospective memory, and the race readouts of PMDC and Delay Theory.
- [Structured responses in cued recall](memory_examples/structured_recall.qvr.md) samples and scores recall responses that are omissions, single items, or ordered pairs.
- [Savings and temporal distinctiveness](memory_examples/forgetting.qvr.md) checks the Memory Chain Model, the savings functional, and the recall summaries of SIMPLE.
- [Rehearsal buffers and continuous report](memory_examples/short_term.qvr.md) checks the buffer experiments of [Atkinson and Shiffrin (1968)](https://doi.org/10.1016/S0079-7421%2808%2960422-3) and the report laws of slots, slots plus averaging, and variable precision.
- [Recognition by recollection and by likelihood](memory_examples/recognition.qvr.md) checks the dual-process model and REM.1.
- [Buffers, searches, and positional codes in recall](memory_examples/recall.qvr.md) checks the recall models of [Atkinson and Shiffrin (1968)](https://doi.org/10.1016/S0079-7421%2808%2960422-3) and the Start–End Model.
- [Context drift and dynamic retrieval](memory_examples/episodic.qvr.md) checks TCM and TCM-DR.
- [Random walks on a semantic network](memory_examples/semantic.qvr.md) checks the network walks of [Abbott et al. (2015)](https://doi.org/10.1037/a0038693).
- [Synaptic cascades and systems consolidation](memory_examples/consolidation.qvr.md) checks the synaptic cascade and the simplified consolidation model.
- [Contextual inference and the instance race](memory_examples/motor.qvr.md) checks the COIN filter, its channel and single-trial cases and franchise prior, and the instance race.

The examples demonstrate how the components are used. Each checks particular observables under one stated design, and each page says which of its values come from the publication and which from a calculation of our own. None fits a model to data.

In the directory of the package, `qvr lock` followed by `qvr test --no-cache src` runs the checks in the literate modules, which compare rational values exactly and floating-point values to within the tolerance that each test states. `python -m pytest -q checks` runs the eleven host-side checks. Ten of them derive the expected values of the examples' tests independently of the modules, and the one for the cued-recall example compares floating-point values with the default tolerances of `torch.testing.assert_close`. `qvr run --exact src/memory_examples/experiments.qvr.md recognition false` prints the probability of two "old" responses in the recognition task, which is $1/4$. `qvr run --exact src/memory_examples/experiments.qvr.md clamp 2` prints the outcome of the motor task as a raw QVR value, whose single path has `records` equal to `[0, 1/4]` and `weight` equal to one.

The entry module imports `memory_examples.experiments`, so that loading the package runs the tests of that module.

```qvr
import memory_examples.experiments
```

## References

- Abbott, J. T., Austerweil, J. L., & Griffiths, T. L. (2015). Random walks on semantic networks can resemble optimal foraging. *Psychological Review*, 122(3), 558–569. [doi:10.1037/a0038693](https://doi.org/10.1037/a0038693)
- Atkinson, R. C., & Shiffrin, R. M. (1968). Human memory: A proposed system and its control processes. In K. W. Spence & J. T. Spence (Eds.), *The Psychology of Learning and Motivation* (Vol. 2, pp. 89–195). Academic Press. [doi:10.1016/S0079-7421(08)60422-3](https://doi.org/10.1016/S0079-7421%2808%2960422-3)
