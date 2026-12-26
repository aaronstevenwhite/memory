# Memory mechanisms

Theories of human memory differ in what they say is stored and how it is retrieved, but many are assembled from a small number of operations: a sum of stored contents weighted by their match to a cue, a context that drifts as items are studied, and a response rule that turns evidence into a response. This package defines those operations separately, each with its source and with tests on worked cases, so that a model built from them can be compared with another on the same predicted responses.

The package implements components and restricted variants of the published models that it cites. Whether a composition of these components reproduces a particular published model, and for which observations, is a separate claim, which the [model coverage](memory_mechanisms/coverage.qvr.md) tables and the [primary model audit](memory_mechanisms/coverage.qvr.md#primary-model-audit) state model by model.

## Modules

The root module re-exports [`memory_mechanisms.association`](memory_mechanisms/association.qvr.md), which defines the pooled trace memory `Pooled`, the associative stores `Matrix` and `Traces`, the record `Keyed` of one binding that `Traces` keeps, and the binary Hopfield network `Hopfield`. Each contract is given beside its definition in that module. The statement below is the whole of the root module's code.

```qvr
export import memory_mechanisms.association
```

The other modules are imported by their own names, and each explains what it defines. The following table lists the main definitions of each module and what they compute. Each row is an operation or a small family of operations, and a model of a particular experiment is assembled from several rows together with a task.

| Module | Main definitions | What they compute |
|---|---|---|
| [`memory_mechanisms.association`](memory_mechanisms/association.qvr.md) | `Pooled`, `Matrix`, `Traces`, `Keyed`, `Hopfield` (`store`, `update_site`, `settle`) | sums of traces weighted by their match to a cue, association matrices, and the binary Hopfield network ([Hopfield, 1982](https://doi.org/10.1073/pnas.79.8.2554)) |
| [`memory_mechanisms.traces`](memory_mechanisms/traces.qvr.md) | `Minerva`, `masked` | the echo of MINERVA 2 and feature masking |
| [`memory_mechanisms.context`](memory_mechanisms/context.qvr.md) | `ContextUpdate`, `Tcm`, `Convex`, `Trajectory`, `unit` | the drift of temporal context, for one input and over a list of inputs |
| [`memory_mechanisms.interference`](memory_mechanisms/interference.qvr.md) | `encode`, `activation`, `Retrieval` | binding, cued activation, and the decision model of direct retrieval in an interference model of working memory, under a response rule of `memory_mechanisms.choice` |
| [`memory_mechanisms.motor`](memory_mechanisms/motor.qvr.md) | `Adaptation`, `Parallel`, `Cascade`, `Trial`, `Schedule` | multirate motor adaptation, for one trial and over a schedule |
| [`memory_mechanisms.choice`](memory_mechanisms/choice.qvr.md) | `rating`, `Ordinal`, `Point`, `ChoiceRule`, `Ratio`, `Gumbel`, `Respond`, `threshold_probability` | ratings from ordered criteria, their law under normal evidence, and the point law of a rating that the evidence fixes, the ratio and Gumbel rules for choosing among alternatives, and retrieval against a noisy threshold |
| [`memory_mechanisms.forgetting`](memory_mechanisms/forgetting.qvr.md) | `RetentionCurve`, `Power`, `Exponential`, `MemoryChain`, `TwoStores`, `Consolidation`, `Parallel`, `Complementary`, `Course`, `Readout`, `History`, `base_level` | retention curves, two-store systems, the strength of a history of uses, and base-level activation $\log \sum_i t_i^{-d}$ in ACT-R |
| [`memory_mechanisms.rehearsal`](memory_mechanisms/rehearsal.qvr.md) | `Buffer`, `Uniform`, `Ranked`, `Residence` | the entry and displacement rules of a rehearsal buffer and the residence of an item in it |
| [`memory_mechanisms.recognition`](memory_mechanisms/recognition.qvr.md) | `Recognition`, `Laws`, `Roc`, `DualProcess`, `rem_mass`, `minerva_mass` | recognition models over k confidence criteria, their ROC points, and REM and MINERVA 2 recognition |

Four further modules contain derivations and tables and export no definitions: [`memory_mechanisms.reductions`](memory_mechanisms/reductions.qvr.md), [`memory_mechanisms.summaries`](memory_mechanisms/summaries.qvr.md), [`memory_mechanisms.coverage`](memory_mechanisms/coverage.qvr.md) with its nine domain pages, and [`memory_mechanisms.survey`](memory_mechanisms/survey.qvr.md). The [composition page](../../cognitive_interface/src/cognitive_interface/composition.qvr.md) of `cognitive_interface` states how a memory is combined with a parser and a task.

The example [recall across sessions](memory_mechanisms/examples/fact_recall.qvr.md) combines the base-level activation of `memory_mechanisms.forgetting` with the Gumbel rule of `memory_mechanisms.choice` between retrieval and a threshold.

## Package references

The works below are cited in the modules and examples of this package. Each entry is followed by the pages that cite it.

- <a id="abbott-et-al-2015"></a>Abbott, J. T., Austerweil, J. L., & Griffiths, T. L. (2015). Random walks on semantic networks can resemble optimal foraging. *Psychological Review*, 122(3), 558–569. [doi:10.1037/a0038693](https://doi.org/10.1037/a0038693)
  Cited in [`memory_mechanisms.coverage.semantic_memory`](memory_mechanisms/coverage/semantic_memory.qvr.md).
- <a id="anderson-et-al-2004"></a>Anderson, J. R., Bothell, D., Byrne, M. D., Douglass, S., Lebiere, C., & Qin, Y. (2004). An integrated theory of the mind. *Psychological Review*, 111(4), 1036–1060. [doi:10.1037/0033-295X.111.4.1036](https://doi.org/10.1037/0033-295X.111.4.1036)
  Cited in [`memory_mechanisms.choice`](memory_mechanisms/choice.qvr.md), [`memory_mechanisms.forgetting`](memory_mechanisms/forgetting.qvr.md).
- <a id="anderson-and-schooler-1991"></a>Anderson, J. R., & Schooler, L. J. (1991). Reflections of the environment in memory. *Psychological Science*, 2(6), 396–408. [doi:10.1111/j.1467-9280.1991.tb00174.x](https://doi.org/10.1111/j.1467-9280.1991.tb00174.x)
  Cited in [`memory_mechanisms.coverage.forgetting`](memory_mechanisms/coverage/forgetting.qvr.md).
- <a id="atkinson-and-shiffrin-1968"></a>Atkinson, R. C., & Shiffrin, R. M. (1968). Human memory: A proposed system and its control processes. In K. W. Spence & J. T. Spence (Eds.), *The Psychology of Learning and Motivation* (Vol. 2, pp. 89–195). Academic Press. [doi:10.1016/S0079-7421(08)60422-3](https://doi.org/10.1016/S0079-7421%2808%2960422-3)
  Cited in [`memory_mechanisms.rehearsal`](memory_mechanisms/rehearsal.qvr.md), [`memory_mechanisms.survey`](memory_mechanisms/survey.qvr.md), [`memory_mechanisms.coverage.recall`](memory_mechanisms/coverage/recall.qvr.md), [`memory_mechanisms.coverage.short_term_memory`](memory_mechanisms/coverage/short_term_memory.qvr.md).
- <a id="baddeley-and-hitch-1974"></a>Baddeley, A. D., & Hitch, G. J. (1974). Working memory. In G. H. Bower (Ed.), *The Psychology of Learning and Motivation* (Vol. 8, pp. 47–89). Academic Press. [doi:10.1016/S0079-7421(08)60452-1](https://doi.org/10.1016/S0079-7421%2808%2960452-1)
  Cited in [`memory_mechanisms.coverage.short_term_memory`](memory_mechanisms/coverage/short_term_memory.qvr.md).
- <a id="blondelle-et-al-2024"></a>Blondelle, G., Quaglino, V., Gounden, Y., Dethoor, A., Duclos, H., & Hainselin, M. (2024). I won’t forget to do it if it’s important: A multinomial processing tree analysis of social importance and monetary reward on event-based prospective memory. *Journal of Cognition*, 7(1), 43. [doi:10.5334/joc.367](https://doi.org/10.5334/joc.367)
  Cited in [`memory_mechanisms.reductions`](memory_mechanisms/reductions.qvr.md), [`memory_mechanisms.coverage.prospective_memory`](memory_mechanisms/coverage/prospective_memory.qvr.md).
- <a id="brown-et-al-2007"></a>Brown, G. D. A., Neath, I., & Chater, N. (2007). A temporal ratio model of memory. *Psychological Review*, 114(3), 539–576. [doi:10.1037/0033-295X.114.3.539](https://doi.org/10.1037/0033-295X.114.3.539)
  Cited in [`memory_mechanisms.coverage.forgetting`](memory_mechanisms/coverage/forgetting.qvr.md).
- <a id="collins-and-loftus-1975"></a>Collins, A. M., & Loftus, E. F. (1975). A spreading-activation theory of semantic processing. *Psychological Review*, 82(6), 407–428. [doi:10.1037/0033-295X.82.6.407](https://doi.org/10.1037/0033-295X.82.6.407)
  Cited in [`memory_mechanisms.coverage.semantic_memory`](memory_mechanisms/coverage/semantic_memory.qvr.md).
- <a id="fusi-et-al-2005"></a>Fusi, S., Drew, P. J., & Abbott, L. F. (2005). Cascade models of synaptically stored memories. *Neuron*, 45(4), 599–611. [doi:10.1016/j.neuron.2005.02.001](https://doi.org/10.1016/j.neuron.2005.02.001)
  Cited in [`memory_mechanisms.coverage.consolidation`](memory_mechanisms/coverage/consolidation.qvr.md).
- <a id="heald-et-al-2021"></a>Heald, J. B., Lengyel, M., & Wolpert, D. M. (2021). Contextual inference underlies the learning of sensorimotor repertoires. *Nature*, 600, 489–493. [doi:10.1038/s41586-021-04129-3](https://doi.org/10.1038/s41586-021-04129-3)
  Cited in [`memory_mechanisms.coverage.motor_memory`](memory_mechanisms/coverage/motor_memory.qvr.md).
- <a id="heathcote-et-al-2015"></a>Heathcote, A., Loft, S., & Remington, R. W. (2015). Slow down and remember to remember! A delay theory of prospective memory costs. *Psychological Review*, 122(2), 376–410. [doi:10.1037/a0038952](https://doi.org/10.1037/a0038952)
  Cited in [`memory_mechanisms.survey`](memory_mechanisms/survey.qvr.md), [`memory_mechanisms.coverage.prospective_memory`](memory_mechanisms/coverage/prospective_memory.qvr.md).
- <a id="henson-1998"></a>Henson, R. N. A. (1998). Short-term memory for serial order: The start-end model. *Cognitive Psychology*, 36(2), 73–137. [doi:10.1006/cogp.1998.0685](https://doi.org/10.1006/cogp.1998.0685)
  Cited in [`memory_mechanisms.coverage.recall`](memory_mechanisms/coverage/recall.qvr.md).
- <a id="hintzman-1984"></a>Hintzman, D. L. (1984). MINERVA 2: A simulation model of human memory. *Behavior Research Methods, Instruments, & Computers*, 16(2), 96–101. [doi:10.3758/BF03202365](https://doi.org/10.3758/BF03202365)
  Cited in [`memory_mechanisms.traces`](memory_mechanisms/traces.qvr.md), [`memory_mechanisms.recognition`](memory_mechanisms/recognition.qvr.md), [`memory_mechanisms.coverage.recognition`](memory_mechanisms/coverage/recognition.qvr.md), [`memory_mechanisms.coverage.semantic_memory`](memory_mechanisms/coverage/semantic_memory.qvr.md).
- <a id="hopfield-1982"></a>Hopfield, J. J. (1982). Neural networks and physical systems with emergent collective computational abilities. *Proceedings of the National Academy of Sciences*, 79(8), 2554–2558. [doi:10.1073/pnas.79.8.2554](https://doi.org/10.1073/pnas.79.8.2554)
  Cited in [`memory_mechanisms.association`](memory_mechanisms/association.qvr.md), [`memory_mechanisms.coverage.consolidation`](memory_mechanisms/coverage/consolidation.qvr.md).
- <a id="horn-et-al-2011"></a>Horn, S. S., Bayen, U. J., Smith, R. E., & Boywitt, C. D. (2011). The multinomial model of prospective memory: Validity of ongoing-task parameters. *Experimental Psychology*, 58(3), 247–255. [doi:10.1027/1618-3169/a000091](https://doi.org/10.1027/1618-3169/a000091)
  Cited in [`memory_mechanisms.coverage.prospective_memory`](memory_mechanisms/coverage/prospective_memory.qvr.md).
- <a id="howard-and-kahana-2002"></a>Howard, M. W., & Kahana, M. J. (2002). A distributed representation of temporal context. *Journal of Mathematical Psychology*, 46(3), 269–299. [doi:10.1006/jmps.2001.1388](https://doi.org/10.1006/jmps.2001.1388)
  Cited in [`memory_mechanisms.context`](memory_mechanisms/context.qvr.md), [`memory_mechanisms.coverage.episodic_memory`](memory_mechanisms/coverage/episodic_memory.qvr.md).
- <a id="kim-and-fanselow-1992"></a>Kim, J. J., & Fanselow, M. S. (1992). Modality-specific retrograde amnesia of fear. *Science*, 256(5057), 675–677. [doi:10.1126/science.1585183](https://doi.org/10.1126/science.1585183)
  Cited in the workspace's [consolidation example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/consolidation.qvr.md).
- <a id="laera-et-al-2025"></a>Laera, G., Del Missier, F., Laloli, S., Zuber, S., Kliegel, M., & Hering, A. (2025). Looking for cues over time: A study on self-initiated monitoring in event-based and time-based prospective memory. *Memory & Cognition*, 53(7), 2094–2110. [doi:10.3758/s13421-025-01700-5](https://doi.org/10.3758/s13421-025-01700-5)
  Cited in [`memory_mechanisms.coverage.prospective_memory`](memory_mechanisms/coverage/prospective_memory.qvr.md).
- <a id="logan-1988"></a>Logan, G. D. (1988). Toward an instance theory of automatization. *Psychological Review*, 95(4), 492–527. [doi:10.1037/0033-295X.95.4.492](https://doi.org/10.1037/0033-295X.95.4.492)
  Cited in [`memory_mechanisms.coverage.motor_memory`](memory_mechanisms/coverage/motor_memory.qvr.md).
- <a id="lohnas-et-al-2015"></a>Lohnas, L. J., Polyn, S. M., & Kahana, M. J. (2015). Expanding the scope of memory search: Modeling intralist and interlist effects in free recall. *Psychological Review*, 122(2), 337–363. [doi:10.1037/a0039036](https://doi.org/10.1037/a0039036)
  Cited in [`memory_mechanisms.survey`](memory_mechanisms/survey.qvr.md), [`memory_mechanisms.coverage.episodic_memory`](memory_mechanisms/coverage/episodic_memory.qvr.md).
- <a id="lohnas-et-al-erratum"></a>Lohnas, L. J., Polyn, S. M., & Kahana, M. J. Erratum to Lohnas et al. (2015), posted by the authors on their laboratory sites and not published by the journal. [https://computationcognitionmemory.syracuse.edu/wp-content/uploads/2022/07/LPK15e.pdf](https://computationcognitionmemory.syracuse.edu/wp-content/uploads/2022/07/LPK15e.pdf)
  Cited in [`memory_mechanisms.survey`](memory_mechanisms/survey.qvr.md), [`memory_mechanisms.coverage.episodic_memory`](memory_mechanisms/coverage/episodic_memory.qvr.md).
- <a id="mcclelland-et-al-1995"></a>McClelland, J. L., McNaughton, B. L., & O’Reilly, R. C. (1995). Why there are complementary learning systems in the hippocampus and neocortex: Insights from the successes and failures of connectionist models of learning and memory. *Psychological Review*, 102(3), 419–457. [doi:10.1037/0033-295X.102.3.419](https://doi.org/10.1037/0033-295X.102.3.419)
  Cited in [`memory_mechanisms.forgetting`](memory_mechanisms/forgetting.qvr.md), [`memory_mechanisms.coverage.consolidation`](memory_mechanisms/coverage/consolidation.qvr.md).
- <a id="murre-and-dros-2015"></a>Murre, J. M. J., & Dros, J. (2015). Replication and analysis of Ebbinghaus’ forgetting curve. *PLOS ONE*, 10(7), e0120644. [doi:10.1371/journal.pone.0120644](https://doi.org/10.1371/journal.pone.0120644)
  Cited in [`memory_mechanisms.forgetting`](memory_mechanisms/forgetting.qvr.md), [`memory_mechanisms.coverage.forgetting`](memory_mechanisms/coverage/forgetting.qvr.md).
- <a id="oberauer-and-lin-2024"></a>Oberauer, K., & Lin, H.-Y. (2024). An interference model for visual and verbal working memory. *Journal of Experimental Psychology: Learning, Memory, and Cognition*, 50(6), 858–888. [doi:10.1037/xlm0001303](https://doi.org/10.1037/xlm0001303)
  Cited in [`memory_mechanisms.interference`](memory_mechanisms/interference.qvr.md), [`memory_mechanisms.coverage.short_term_memory`](memory_mechanisms/coverage/short_term_memory.qvr.md).
- <a id="paron-et-al-2025"></a>Paron, M. D., Paron, J. D., & Kahana, M. J. (2025). A dynamic model of context-based retrieval. *Journal of Mathematical Psychology*, 127, 102957. [doi:10.1016/j.jmp.2025.102957](https://doi.org/10.1016/j.jmp.2025.102957)
  Cited in [`memory_mechanisms.coverage.episodic_memory`](memory_mechanisms/coverage/episodic_memory.qvr.md).
- <a id="polyn-et-al-2009"></a>Polyn, S. M., Norman, K. A., & Kahana, M. J. (2009). A context maintenance and retrieval model of organizational processes in free recall. *Psychological Review*, 116(1), 129–156. [doi:10.1037/a0014420](https://doi.org/10.1037/a0014420)
  Cited in [`memory_mechanisms.coverage.episodic_memory`](memory_mechanisms/coverage/episodic_memory.qvr.md), [`memory_mechanisms.coverage.recall`](memory_mechanisms/coverage/recall.qvr.md).
- <a id="raaijmakers-and-shiffrin-1981"></a>Raaijmakers, J. G. W., & Shiffrin, R. M. (1981). Search of associative memory. *Psychological Review*, 88(2), 93–134. [doi:10.1037/0033-295X.88.2.93](https://doi.org/10.1037/0033-295X.88.2.93)
  Cited in [`memory_mechanisms.survey`](memory_mechanisms/survey.qvr.md), [`memory_mechanisms.coverage.recall`](memory_mechanisms/coverage/recall.qvr.md).
- <a id="shiffrin-and-steyvers-1997"></a>Shiffrin, R. M., & Steyvers, M. (1997). A model for recognition memory: REM—retrieving effectively from memory. *Psychonomic Bulletin & Review*, 4(2), 145–166. [doi:10.3758/BF03209391](https://doi.org/10.3758/BF03209391)
  Cited in [`memory_mechanisms.recognition`](memory_mechanisms/recognition.qvr.md), [`memory_mechanisms.coverage.recognition`](memory_mechanisms/coverage/recognition.qvr.md).
- <a id="smith-et-al-2006"></a>Smith, M. A., Ghazizadeh, A., & Shadmehr, R. (2006). Interacting adaptive processes with different timescales underlie short-term motor learning. *PLoS Biology*, 4(6), e179. [doi:10.1371/journal.pbio.0040179](https://doi.org/10.1371/journal.pbio.0040179)
  Cited in [`memory_mechanisms.motor`](memory_mechanisms/motor.qvr.md), [`memory_mechanisms.coverage.motor_memory`](memory_mechanisms/coverage/motor_memory.qvr.md).
- <a id="smith-and-bayen-2004"></a>Smith, R. E., & Bayen, U. J. (2004). A multinomial model of event-based prospective memory. *Journal of Experimental Psychology: Learning, Memory, and Cognition*, 30(4), 756–777. [doi:10.1037/0278-7393.30.4.756](https://doi.org/10.1037/0278-7393.30.4.756)
  Cited in [`memory_mechanisms.coverage.prospective_memory`](memory_mechanisms/coverage/prospective_memory.qvr.md).
- <a id="spens-and-burgess-2024"></a>Spens, E., & Burgess, N. (2024). A generative model of memory construction and consolidation. *Nature Human Behaviour*, 8(3), 526–543. [doi:10.1038/s41562-023-01799-z](https://doi.org/10.1038/s41562-023-01799-z)
  Cited in [`memory_mechanisms.coverage.consolidation`](memory_mechanisms/coverage/consolidation.qvr.md).
- <a id="strickland-et-al-2018"></a>Strickland, L., Loft, S., Remington, R. W., & Heathcote, A. (2018). Racing to remember: A theory of decision control in event-based prospective memory. *Psychological Review*, 125(6), 851–887. [doi:10.1037/rev0000113](https://doi.org/10.1037/rev0000113)
  Cited in [`memory_mechanisms.coverage.prospective_memory`](memory_mechanisms/coverage/prospective_memory.qvr.md).
- <a id="taatgen-and-lee-2003"></a>Taatgen, N. A., & Lee, F. J. (2003). Production compilation: A simple mechanism to model complex skill acquisition. *Human Factors*, 45(1), 61–76. [doi:10.1518/hfes.45.1.61.27224](https://doi.org/10.1518/hfes.45.1.61.27224)
  Cited in [`memory_mechanisms.coverage.motor_memory`](memory_mechanisms/coverage/motor_memory.qvr.md).
- <a id="van-den-berg-et-al-2012"></a>van den Berg, R., Shin, H., Chou, W.-C., George, R., & Ma, W. J. (2012). Variability in encoding precision accounts for visual short-term memory limitations. *Proceedings of the National Academy of Sciences*, 109(22), 8780–8785. [doi:10.1073/pnas.1117465109](https://doi.org/10.1073/pnas.1117465109)
  Cited in [`memory_mechanisms.coverage.short_term_memory`](memory_mechanisms/coverage/short_term_memory.qvr.md).
- <a id="van-der-velde-et-al-2026"></a>van der Velde, M., Sense, F., Borst, J. P., & van Rijn, H. (2026). Explaining forgetting at different timescales requires a time-variant forgetting function. *npj Science of Learning*, 11, 64. [doi:10.1038/s41539-026-00447-1](https://doi.org/10.1038/s41539-026-00447-1)
  Cited in [`memory_mechanisms.coverage.forgetting`](memory_mechanisms/coverage/forgetting.qvr.md), [`memory_mechanisms/examples/fact_recall`](memory_mechanisms/examples/fact_recall.qvr.md).
- <a id="winocur-1990"></a>Winocur, G. (1990). Anterograde and retrograde amnesia in rats with dorsal hippocampal or dorsomedial thalamic lesions. *Behavioural Brain Research*, 38(2), 145–154. [doi:10.1016/0166-4328(90)90012-4](https://doi.org/10.1016/0166-4328%2890%2990012-4)
  Cited in [`memory_mechanisms.forgetting`](memory_mechanisms/forgetting.qvr.md).
- <a id="yonelinas-1994"></a>Yonelinas, A. P. (1994). Receiver-operating characteristics in recognition memory: Evidence for a dual-process model. *Journal of Experimental Psychology: Learning, Memory, and Cognition*, 20(6), 1341–1354. [doi:10.1037/0278-7393.20.6.1341](https://doi.org/10.1037/0278-7393.20.6.1341)
  Cited in [`memory_mechanisms.recognition`](memory_mechanisms/recognition.qvr.md), [`memory_mechanisms.coverage.recognition`](memory_mechanisms/coverage/recognition.qvr.md).
- <a id="zhang-and-luck-2008"></a>Zhang, W., & Luck, S. J. (2008). Discrete fixed-resolution representations in visual working memory. *Nature*, 453, 233–235. [doi:10.1038/nature06860](https://doi.org/10.1038/nature06860)
  Cited in [`memory_mechanisms.interference`](memory_mechanisms/interference.qvr.md), [`memory_mechanisms.coverage.short_term_memory`](memory_mechanisms/coverage/short_term_memory.qvr.md).

