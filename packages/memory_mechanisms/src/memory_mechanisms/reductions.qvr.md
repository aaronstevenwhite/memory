---
title: "Reductions between models of memory"
---

A model of memory specifies how experience changes memory, how a cue elicits evidence, and how that evidence generates a response. A color report, a recognition judgment, and the order of several recalls can thus depend on the same latent state while measuring different aspects of it. This page asks which transformations of a model preserve the law of those measurements.

We call a map from the states of one model to those of another a *translation*, and the claim that a translation preserves the law of a record a *reduction*. The page makes two claims. First, a sum of independently cued trace contributions has a sufficient matrix representation when the matching function factors through finitely many features and the allowed interventions commute with the representation. Second, a translation of states that commutes with the joint transition of response and state preserves the law of every complete record of a shared adaptive experiment.

## Cue-dependent superposition

Let occurrence $i$ have a key $k_i$, a value $v_i$, and a gain $g_i$. For real vectors and a fixed feature map $\phi$, suppose that the evidence for a response to the cue $q$ is

$$
E(q)=\sum_i g_i v_i\langle \phi(k_i),\phi(q)\rangle .
$$

We encode an occurrence by adding $g_i v_i\phi(k_i)^\top$ to a matrix $B$, which is initialized to zero or to a stated matrix of prior associations, and we retrieve by computing $B\phi(q)$. By linearity, the matrix gives the same evidence as the sum for every cue that $\phi$ represents. The key and the cue can also have distinct feature maps, as long as the inner product of their images gives the match.

A potential worry is that this representation is trivial, since any finite table of matches can be represented with one-hot keys. While such a representation always exists, its dimension can grow with the number of possible cues. The reduction is of use when the dimensions of the matrix are fixed before the trial and the same read commutes with incremental encoding, in which case the matrix preserves retrieval while discarding the identities of the occurrences. An intervention that removes selected occurrences, or a readout of their metadata, can still require those identities.

A common retention factor $\delta$ commutes with the translation because it acts by scalar multiplication on both the store and the matrix. Since the commutation holds for each encoding step, induction on the number of occurrences extends it to any study sequence.

## Observable records

A task with state $w$ either determines its next input from $w$ or declares the trial complete. A model's kernel at input $i$ gives a finite joint law of the next state $s'$ and the action $a$, and the task uses $a$ to update $w$ and optionally to record a value. The law of a trial gives each pair of a record and an ending a probability, which is the sum over the paths that produce the pair of the product of the conditional weights along each path.

For a map $f$ on states, the commutation condition requires that

$$
(f\times \mathrm{id})_*K_{\mathrm{fine}}(s,i)
=K_{\mathrm{coarse}}(f(s),i)
$$

for every reachable state $s$ and every input $i$ that the task offers. Under this condition, $f$ preserves the joint law of the action and the translated successor state, and the condition thus permits induction through a task whose next input depends on a previous action. In the simplest case, the branches of the two kernels correspond one to one after translation, and the induction gives equal lists of weighted records. The condition also allows several fine successors to share one translated successor, in which case their weights are summed, and since multiplication distributes over the sum, the mass of each complete record is unchanged.

A [run](../../../interaction/src/interaction/runs.qvr.md#tasks-and-the-probability-of-a-record) of a model through a task distinguishes a record after which the task has ended from one that reaches the horizon of the run, and such a record is truncated if the task would still offer an input. A recorded stop can be an action of the model, in which case the choice between producing an output and stopping is part of the transition law. A translation that matches the law of a single probe can thus leave both the stopping rule and the law of later responses unidentified.

The following sections of the module pages apply the two claims to the models that the package implements, and each identifies the predictions that require further mechanisms.

- [MINERVA 2](traces.qvr.md#minerva-2)
- [Direct retrieval in the interference model](interference.qvr.md#direct-retrieval-in-the-interference-model)
- [Binary attractor associations](association.qvr.md#binary-attractor-associations)
- [Time-variant fact recall](examples/fact_recall.qvr.md#time-variant-fact-recall)
- [Multirate motor adaptation](motor.qvr.md#multirate-motor-adaptation)

## Event-based prospective memory

The multinomial processing tree in Figure 1 of [Blondelle et al. (2024)](https://doi.org/10.5334/joc.367) has four cue conditions, which cross target status with whether the colors of the ongoing task match. Its latent branches are detection of the color relation, prospective preparation, retrospective discrimination of targets, and guessing on either dimension.

Let $q$ denote the probability of the intention response. On a target trial, $q=P[M_1+(1-M_1)g]$, and on a nontarget trial, $q=P(1-M_2)g$. The same expression holds for either outcome of color detection. In the branches without an intention response, the match response thus has conditional probability $b=C_1+(1-C_1)c$ on a match trial and $b=(1-C_2)c$ otherwise.

Summing the leaves yields the probabilities $(q,(1-q)b,(1-q)(1-b))$ for the intention, match, and nonmatch responses. These three branches preserve the categorical law for all four cue conditions, and the same transition can be used inside a task that offers arbitrary sequences of the conditions. The fitted model in the source keeps a single parameter $M$ in place of $M_1$ and $M_2$ and uses $c=.50$ and $g=.08$. The reduction concerns Figure 1 and the category counts. It makes no prediction about timing, and the frequencies alone do not identify a causal monitoring process.

The [prospective memory example](https://github.com/aaronstevenwhite/human-memory/blob/v0.1.0/examples/memory_examples/src/memory_examples/prospective.qvr.md) states the tree as a program that draws each latent branch and sums it out, so that the weight of the program at a response is the probability of that response. Its test checks the twelve response probabilities of the four conditions at one parameter vector, one condition at a time. The three-branch law is an [interruption](../../../interaction/src/interaction.qvr.md#operations-on-a-step), which gives the intention response probability $q$ and gives the remaining $1-q$ to the law of the two ongoing responses, with weights $b$ and $1-b$. An interruption also admits a different successor state on the interrupting outcome or on each outcome of the fallback law.

## Models without a checked reduction

The context module implements a unit-vector update that several models share. If $c' = \rho c + \beta u$ for unit vectors $c$ and $u$, solving $\|c'\|^2=1$ gives $\rho = -\beta\langle c,u\rangle + \sqrt{1-\beta^2+\beta^2\langle c,u\rangle^2}$. The tests of the [`context` module](context.qvr.md) check this geometry for an orthogonal input and for a list of three inputs. Identifying a published model with the operation also requires specifying when inputs come from features, from reinstatement, or from changes of source, and which race, suppression, and stopping mechanism draws the next response. The package has no checked reduction of a full model of contextual free recall.

Three questions remain open: (i) which continuous-time response kernels can preserve recall order, confidence, latency, and censoring jointly; (ii) which replay-dependent updates preserve the predictions of consolidation models; and (iii) which observable or intervention distinguishes trace loss, context change, and shifts of the response threshold when accuracy agrees. The coverage tables, which [Model coverage](coverage.qvr.md) links, give the specific variants that motivate each question.

## References

- Blondelle, G., Quaglino, V., Gounden, Y., Dethoor, A., Duclos, H., & Hainselin, M. (2024). I won’t forget to do it if it’s important: A multinomial processing tree analysis of social importance and monetary reward on event-based prospective memory. *Journal of Cognition*, 7(1), 43. [doi:10.5334/joc.367](https://doi.org/10.5334/joc.367)
