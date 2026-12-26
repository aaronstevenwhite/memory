---
title: "Composing cognitive models"
---

An experiment on language or perception engages several cognitive systems at once. A model of reading, for instance, may combine a parser, a memory from which the parser retrieves earlier phrases, and a task whose next stimulus depends on the reader's response. Each of these models has its own states and its own account of time, so combining them requires a statement of what passes between them and when.

The following sections state what a model must specify to be combined with others, and the package realizes these requirements for lists of timed events. The package's tests do not check the conditions stated here.

## Causality

Let $I_{\le t}$ and $O_{\le t}$ be the spaces of input and output traces through time $t$, with restriction maps $r^I_{s,t}$ and $r^O_{s,t}$ for $s\le t$. A trace may consist of marked events, sampled arrays, continuous paths, or several of these on different ports. We write $F_t(\cdot\mid i)$ for the law of a model's outputs through $t$ given the input trace $i\in I_{\le t}$. The model is *causal* if the law of its outputs through $s$ depends only on the inputs through $s$,

$$
(r^O_{s,t})_* F_t(\cdot\mid i) = F_s(\cdot\mid r^I_{s,t}\, i).
\tag{1}
$$

The times in (1) are the times at which information becomes available to the model, which may be later than the times at which the corresponding events occur. An analysis of a whole trial can thus be an output, provided that it is emitted once all of its evidence has arrived.

Equation (1) does not by itself determine a law for models that affect one another at the same instant. A coupling must also say how such mutual dependence is resolved, whether by a schedule, by a delay, or by joint dynamics that have a unique solution.

## A model as a transition

For a model that proceeds by events, let $U$ and $V$ be the spaces of incoming and outgoing events. A realization has a private state in $M$, an initial law, and a probability kernel

$$
K_M \colon M\times U\longrightarrow \mathcal P(M\times V).
\tag{2}
$$

At state $m$ and input $u$, the kernel gives a joint law of the next state $m'$ and the exported event $v$. The state can be the entire history, and a smaller state suffices if it retains what future interactions depend on. The types of events can distinguish encoding, retrieval, and the passage of time, with a silent event for a step in which the model changes its state and exports nothing. If a trial can end early, the end of the trial is one of the events.

## A memory combined with a parser

Suppose that a parser sends a request to a memory and waits for the reply. Let $p$ be the state of the parser, $x$ the available input, $p^*$ the state of the parser between request and reply, and $a$ an action that the task can observe. The joint step factors into three kernels,

$$
P_0(dp^*,du\mid p,x)\,
K_M(dm',dv\mid m,u)\,
P_1(dp',da\mid p^*,v).
\tag{3}
$$

The law of the composed step integrates out $p^*$, $u$, and $v$, except for events that the experiment records. The factorization is an assumption about cognition: given $m$ and $u$, the memory behaves in the same way whatever state of the parser gave rise to the request. If a fluctuating attentional state affects both operations, for instance, then (3) holds only once that state is included in $m$ or $u$.

The reply can affect the predictions in two ways, which differ in whether $P_1$ depends on $v$.

1. If $P_1$ does not depend on $v$, the analysis that the parser builds is unaffected by retrieval. The observation model can still use a statistic of the memory's law, such as its entropy or the surprisal of the phrase that the parser needed. The entropy is available at the time of the request, but the surprisal is available only once the parser has identified that phrase.
2. If $P_1$ depends on $v$, the retrieved item changes the parse. A failure to retrieve can lead to a repair, for instance, and the task can use $a$ to decide which input arrives next. The observation model then needs the law of the joint trajectories of the parser, the memory, and the task.

When several trajectories are possible, the likelihood of a record $y$ is a sum over the joint histories $h$ of the models, $p(y)=\sum_h p(h)\,p(y\mid h)$. This sum keeps the dependence between observations that share a history. A regression on a predictor averaged over histories is a different model with a likelihood of its own.

## When one model can replace another

Two models are interchangeable if they give the same law of exported events in composition with every parser and task that can use them. Any observation model defined on the exported events then gives the same law of the record. Agreement for one fixed sequence of stimuli establishes less, since it does not cover tasks that adapt to the responses.

A sufficient condition can be checked one step at a time. Let $\phi\colon M\to\overline M$ map the states of a model to those of a proposed replacement. The condition is that

$$
(\phi\times\mathrm{id}_V)_* K_M(\cdot\mid m,u)
=K_{\overline M}(\cdot\mid\phi(m),u)
\tag{4}
$$

for every reachable state $m$ and permitted input $u$. This is the commutation condition of [Reductions between models](../../../memory_mechanisms/src/memory_mechanisms/reductions.qvr.md#observable-records), where the map is written $f$. In finite spaces, the left side adds the probabilities of all transitions that have the same exported event and the same image of the next state.

If the replacement starts from the image of the initial law, then after each event the two compositions assign the same law to the image of the state and the history of exported events. The parser and the task choose their next steps from that history alone, so the equality holds for every finite trace by induction.

Equality of the retrieval probabilities at each probe is weaker than (4). Suppose that two models each return one of two items with equal probability at a first probe and at a second, but that one model repeats its first response and the other reverses it. The probabilities at each probe are the same, though the records of trials that continue only after a particular first response differ. Condition (4) excludes this case because it concerns the joint law of the event and the next state.

The same map of states can also satisfy (4) for one type of event and fail it for another. Let the state be a pair of strengths $(a,b)$ with $a,b>0$, let a probe leave it unchanged, and let $\phi(a,b)=a+b$. If the probe exports the total strength, (4) holds. If it exports an item sampled in proportion to its strength, then exchanging unequal $a$ and $b$ changes the probability of the first item but leaves the sum unchanged, so (4) fails.

The [summaries of memory for retrieval](../../../memory_mechanisms/src/memory_mechanisms/summaries.qvr.md) apply (4) to models in `memory_mechanisms`. [Translating between representations](adapters.qvr.md#translating-between-representations) gives the form of the condition that also translates inputs and events from one theory's terms to another's.

## Elapsed time

If a retrieval takes time, the exported event has the time at which it resolves, and the choice of item and the time are drawn jointly. Other input may arrive in the meantime, so the state must hold the requests that are still pending, and the composition must order arrivals and resolutions. For two such models to be interchangeable, (4) must hold for the times as well as the items.

The [`cognitive_interface.finite`](finite.qvr.md) module gives the probability of a record of a timed model, which is a program that reads the time of each of its inputs once a clock has admitted them. The `parser_observers.timed` module of [Parser Linking](https://github.com/aaronstevenwhite/parser-linking) provides a queue of timers and routes the parser's actions to the task, with a single successor at each step.

## A model of vision

Nothing above is specific to memory. A model of vision might receive images and export a distribution over locations and features that changes with time. A controller could convert that distribution to eye movements, which change the next image, and a memory could retain a representation of an object or return a prior over its location. The models may retain different information and run at different rates.

The coupling then states what counts as an encoding event for the memory, whether a retrieved item can shift attention, and which observations are available before the next action. These choices belong to the theory of vision or to the experiment. For this reason `cognitive_interface` has no types for probes, traces, or retrieval, and it does not depend on `memory_mechanisms`.
