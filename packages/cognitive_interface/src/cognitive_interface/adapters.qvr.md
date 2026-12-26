---
title: "Connecting a model"
---

A model of memory in language processing is used together with a grammar, a semantic theory, or a parser, each of which is developed on its own terms. We refer to the code that connects such a theory to `cognitive_interface` as an *adapter*. The interface states when information is available and how models are combined, and the theory states what counts as evidence and what follows from it. This page describes what an adapter must state: the operations that it supplies, and what it takes from a grammar, a semantic theory, and a parser.

## Operations

An account of memory in processing can be factored into operations, each with its own scientific commitments. A storage operation encodes or learns a representation from an event. An access operation maps a cue and the available state to retrieved evidence or to a failure. A transition uses that evidence together with the current grammatical state, a semantic operation interprets or updates a state, and an observation measures the result or the output of one of these operations.

Stored knowledge may consist of lexical entries, constructions, feature structures, or learned associations that affect access to them, and a deterministic lookup in a lexicon is a special case of access. Incremental processing may also retain partial derivations, unresolved dependencies, and predictions. The factorization places no boundary between long-term and short-term stores: a model with distinct stores can retrieve from one into the other, and a model with one store can implement the same operations over it. Which representations are stored, updated, and eligible together is part of the theory.

A sequential account often has four parts: (i) a cue, which depends only on the available state and input; (ii) an access rule; (iii) a licensing operation, which can keep typed failures and unsatisfied requirements; and (iv) a transition or observation. If cue matching factors through fixed features and the updates of memory commute with the translation, an association model can replace its list of traces by an additive summary, as the section on [cue-dependent superposition](../../../memory_mechanisms/src/memory_mechanisms/reductions.qvr.md#cue-dependent-superposition) of `memory_mechanisms.reductions` argues. That reduction is a claim to be checked for each model, and it leaves the cue, the licensing, and the use of the retrieved evidence as separate operations.

## Translating between representations

An adapter that translates a theory's own transitions into those of another model should state the condition under which the two agree. Let $K_N$ be the theory's joint law of the next state and the exported event, let $\pi$ translate states, $\rho$ exported events, and $\iota$ inputs, and let $K_C$ be the step of the other model. The condition is

$$
(\pi\times\rho)_* K_N(\cdot\mid s,e)
= K_C(\cdot\mid\pi(s),\iota(e))
$$

for every reachable state $s$ and permitted input $e$. This is the commutation condition of [Reductions between models](../../../memory_mechanisms/src/memory_mechanisms/reductions.qvr.md#observable-records), with translations of events and inputs added to its map $f$ on states. With corresponding initial laws, a translation of events that preserves availability, and the same interventions by the task, induction then gives equal laws of the translated records. The states must include whatever affects the transition or the observation, such as partial derivations, the eligibility of hypotheses, unresolved requirements, errors, and unresolved outcomes.

For a weaker claim, a weaker condition suffices: for a semantic update, it is enough to relate the denotations or information states before and after the update. For a claim about a measurement alone, a common observation of the translated trace suffices, and the theory's own transitions remain the reference. A check of a readout on a completed proof establishes only that readout for that evidence.

## Grammars

The representations in the following table can serve as stored entries, as views (shared projections of the grammar's evidence), or as processing states. The table gives, for each grammar formalism, what a model might store or access and what it would have to carry through processing. The types do not decide how memory is organized in time, and the modules named belong to other workspaces.

| Grammar | Knowledge that can be stored or accessed | Information carried through processing |
| --- | --- | --- |
| Shared representations (`grammar`) | `grammar.sign.Sign` for a category with a term, `grammar.features.Bundle` for flat features, `grammar.structures.Graph` and `grammar.sorts.Hierarchy` for typed feature structures, and rule schemas for constructions | located derivations, signs with spans, chart entries, or a view of the grammar's own state that keeps the relevant hypotheses |
| Combinatory categorial grammar (CCG) | lexical signs, `categorial.Category` templates, and rule schemas | chart spans and categories with their rule histories |
| Minimalist grammar (MG) | `mg.derivations.Entry` and `mg.chains.Stack` for lexical specifications, and stored constructions where a model posits them | expressions, active movers and their features, and outstanding licensing requirements |
| Type-logical grammar (TLG) | category templates, lexical meanings, and proof schemas | antecedents, sequents, and their outstanding hypotheses |

A model may use a shared view of the evidence, such as a sign, a chart, a located derivation, or a feature graph. `grammar.interpretation.Interpreter` maps the grammar's evidence to such a view or to the grammar's diagnostic, and a second interpreter can be applied if retrieving or using memory can also fail. A model may instead need the grammar's own evidence and operations. CCG and TLG can interpret their proofs as categorial signs, and MG takes an interpretation of its proof and checked expression from the caller.

For other formalisms the evidence may be a derivation together with its derived tree, as in tree-adjoining grammar, or a feature graph with shared nodes, as in head-driven phrase structure grammar. If a model tests reentrancy, the view must record whether two paths lead to the same node as well as whether their labels are equal.

The view should be the smallest one that preserves the intended law. For a readout, equal views must give equal readouts under the same cue. For search or interpretation, they must also give the same observable and translated successor laws under the permitted interventions. For instance, a memory weight that favors derivations ending in Move can separate two candidates that have the same view as clauses, while the grammar's acceptance decisions stay the same.

An online model must take its candidates from what the grammar can expose at the current prefix, including open requirements and their resolution. `mg.memory.annotate` visits a completed proof, so it can measure a replay of a derivation, but the times in such a replay do not show that its evidence was available to an incremental parser. An incremental model can instead hold the partial MG expressions of a prefix in the state of a timed observer such as `parser_observers.timed` from Parser Linking.

## Semantics

An adapter can interpret a meaning supplied by a grammar, or it can read a semantic state directly. In the first case the grammar's interpreter runs first, followed by the domain's valuation, and in the second the context and its operations stay in the semantic formalism. An encoding can store the interpreted value or the evidence needed to interpret it later. The two agree only if the denotation is the same in the contexts of encoding and retrieval.

A pronoun whose assignment changes between the two contexts is a case in which they differ. The theory then decides whether the adapter keeps the assignment or interprets the retrieved representation again in the current context.

Two theories can receive the same recalled content and still differ in their states. Two probabilistic common grounds, for instance, can agree on which worlds remain possible after the same proposition is recalled, but assign different conditional probabilities. Sharing the recalled content thus shows that memory is used in the same way at the probe, while the semantic theory determines the update and the value of the resulting state.

In probabilistic dynamic semantics, derivations are reweighted globally, and their evidence stays inside the semantic component. An adapter for it can retrieve the readings of a statement and then condition on them, so that the program of a timed model of `cognitive_interface.finite` normalizes only the law of the response that follows.

## Location of an adapter

An adapter should be in the workspace of the theory or experiment whose assumptions it makes. `cognitive_interface` and `memory_mechanisms` thus need no dependency on any of those theories.
