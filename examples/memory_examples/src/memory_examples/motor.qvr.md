---
title: "Contextual inference and the instance race"
description: "Checked reductions of the COIN model of Heald, Lengyel, and Wolpert (2021) and of the instance theory of Logan (1988)."
---

## Heald et al. 2021

In the Contextual Inference (COIN) model of Heald et al., a latent context determines the distribution of cues and which motor memory generates the feedback. Fix the set of contexts and the parameters $\Pi,\Phi,(a_j,d_j)_j,Q,R$, where $\Pi$ gives the context transitions, $\Phi$ gives the cue likelihoods, and $Q$ and $R$ are the process and feedback variances. Given conditionally independent Gaussian initial states, keep a weighted component for every history of discrete contexts, and propagate its state means and variances as $m_j^-=a_jm_j+d_j$ and $V_j^-=a_j^2V_j+Q$.

Extend a parent component ending in context $i$ by each choice $j$, multiplying its weight by $\Pi_{ij}\Phi_{j,q}$ for the observed cue $q$, and normalize jointly over parents and choices. Before feedback, the commanded compensation is the weighted mean of the active $m_j^-$. After numeric feedback $y$, multiply the weight of each extended component by the normal density with mean $m_j^-$ and variance $V_j^-+R$, normalize again, and update only the active coordinate with $K_j=V_j^-/(V_j^-+R)$, $m_j^+=m_j^-+K_j(y-m_j^-)$, and $V_j^+=(1-K_j)V_j^-$. On a channel trial, skip both the feedback weight and the measurement update.

Composition of branches and weighted pooling give the exact motor command and the exact law of belief conditional on the history for this finite filter with fixed parameters, provided that the caller supplies the Gaussian densities and the numeric feedback. The first block states the filter in two ways. One keeps a component for every history of contexts, and the other is a program over trials, `coin`, which draws the context of each trial, observes the cue from that context, and scores the feedback by the evidence of the active memory. A test checks that the weight of the program is the evidence of the filter over histories.

Collapsing the context histories can lose the dependence between the mean of a state and its assignment probability ([Heald et al., 2021, Methods Eqs. 3–6, 11–17 and SI Eqs. S14–S18, Algs. 2–3](https://doi.org/10.1038/s41586-021-04129-3)).

```qvr
import std.weights as Weights
import std.data as D
import std.statespace as SS
import memory_mechanisms.association as A
import memory_mechanisms.racing as Race
import chronometry.laws as Laws
import observation as O

object Trial : FinSet 1
object History : FinSet 8

# Two contexts with Pi = [[.9, .1], [.2, .8]], cue likelihoods
# [[.8, .2], [.3, .7]], a = (.95, .9), d = (.01, -.01), Q = .0004 and
# R = .0025; initial means (.2, -.1) and variances (.01, .02); the first
# context has law (.6, .4). Trials 1 and 2 show cue 0 with feedback .25 and
# .3; trial 3 shows cue 1 on a channel.
define histories() : Int[Fin 8, Fin 3] !{} =
    let h : Int[Fin 8, Fin 3] = [[0, 0, 0], [0, 0, 1], [0, 1, 0], [0, 1, 1], [1, 0, 0], [1, 0, 1], [1, 1, 0], [1, 1, 1]]
    return h

define history_prior() : Real[Fin 8] !{} =
    let h <- histories()
    let pi : Real[Fin 2, Fin 2] = [[0.9, 0.1], [0.2, 0.8]]
    let first = [0.6, 0.4]
    return for k : Fin 8. first[h[k, 0]] * pi[h[k, 0], h[k, 1]] * pi[h[k, 1], h[k, 2]]

# The filter of one history is a linear-Gaussian state-space model whose
# loading picks the active context: one step is the builtin Kalman
# prediction and update that std.statespace is built from, and a channel
# trial is an observation of weight zero. The state is the Gaussian message
# over both memories, the log evidence so far, and the predicted mean of the
# active memory, which is the commanded compensation.
record Belief {command : Real, covariance : Real[Fin 2, Fin 2], evidence : Real, mean : Real[Fin 2]}

define dynamics() : Real[Fin 2, Fin 2] !{} =
    let f : Real[Fin 2, Fin 2] = [[0.95, 0.0], [0.0, 0.9]]
    return f

# The context of a trial is held as a real number, since the parameters of a
# declared distribution are real tensors.
define loading(c : Real) : Real[Fin 1, Fin 2] !{} =
    return for i : Fin 1, j : Fin 2. select(real(int(j)) == c, 1.0, 0.0)

define coin_step(c : Real, y : Real, w : Real, s : Belief) : Belief !{} =
    let f <- dynamics()
    let h <- loading(c)
    let predicted = kalman_predict(s.mean, s.covariance, f, [0.01, -0.01], [[0.0004, 0.0], [0.0, 0.0004]])
    let updated = kalman_update(predicted.mean, predicted.covariance, [y], h, [0.0], [[0.0025]], w)
    return {command = sum(h[0] * predicted.mean), covariance = updated.covariance, evidence = s.evidence + updated.log_evidence, mean = updated.mean}

define start() : Belief !{} =
    return {command = 0.0, covariance = [[0.01, 0.0], [0.0, 0.02]], evidence = 0.0, mean = [0.2, -0.1]}

define filtered_history[m : Nat](contexts : Real[Fin m], ys : Real[Fin m], weights : Real[Fin m]) : Belief !{} =
    let first <- start()
    fold(for t : Fin m. int(t), first, s -> t -> coin_step(contexts[t], ys[t], weights[t], s))

# The law of the feedback on the two feedback trials given the contexts that
# produced them.
distribution Feedback(contexts : Real[Fin 2]) : Real[Fin 2]
    define log_density(ys : Real[Fin 2]) : Real !{} =
        let last <- filtered_history[2](contexts, ys, [1.0, 1.0])
        return last.evidence

# The filter as a program: the history is drawn from its law given the
# cues, and the feedback is observed from the law of its contexts.
program filtered(cued : Real[Fin 8], contexts : Real[Fin 8, Fin 2], fed : Real[Fin 2]) : Trial -> Trial
    marginalize k : History <- Categorical(probs=cued)
        let c = contexts[k]
        observe fed <- Feedback(contexts=c)
    return fed

# The law of the histories joint with the cues 0, 0, 1 that they show.
define cue_joint() : Real[Fin 8] !{} =
    let h <- histories()
    let prior <- history_prior()
    let phi : Real[Fin 2, Fin 2] = [[0.8, 0.2], [0.3, 0.7]]
    return for k : Fin 8. prior[k] * phi[h[k, 0], 0] * phi[h[k, 1], 0] * phi[h[k, 2], 1]

define fed_contexts() : Real[Fin 8, Fin 2] !{} =
    let h <- histories()
    return for k : Fin 8, t : Fin 2. real(h[k, int(t)])

define feedback_weight(cued : Real[Fin 8], contexts : Real[Fin 8, Fin 2]) : Real[Fin 2] * LogWeight !{} =
    handle score with Weights.weigh[Real[Fin 2]] in
        filtered(cued, contexts, [0.25, 0.3])

# The evidence for the cues and the feedback: the mass of the cues times the
# program's marginal likelihood of the feedback given them.
define evidence() : Real !{} =
    let joint <- cue_joint()
    let contexts <- fed_contexts()
    let run <- feedback_weight(joint / sum(joint), contexts)
    return sum(joint) * exp(weight_value(run[1]))

# The command on trial 3: each history's predicted mean of its active
# context, pooled by the history's weight given the cues and the feedback.
define command() : Real !{} =
    let h <- histories()
    let joint <- cue_joint()
    let contexts <- fed_contexts()
    let likelihoods <- traverse(for k : Fin 8. int(k), k -> Feedback.log_density(contexts[k], [0.25, 0.3]))
    let weights = joint * exp(likelihoods)
    let commands <- traverse(for k : Fin 8. int(k), k -> history_command(h[k]))
    return sum(weights * commands) / sum(weights)

define history_command(contexts : Int[Fin 3]) : Real !{} =
    let last <- filtered_history[3](for t : Fin 3. real(contexts[t]), [0.25, 0.3, 0.0], [1.0, 1.0, 0.0])
    return last.command

# The same feedback law from the varying-matrix likelihood of std.statespace.
define varying(k : Int) : Real !{} =
    let contexts <- fed_contexts()
    let f <- dynamics()
    let loadings = for t : Fin 2, i : Fin 1, j : Fin 2. select(real(int(j)) == contexts[k, t], 1.0, 0.0)
    SS.log_likelihood_varying[2, 1, 2](for t : Fin 2. f, for t : Fin 2. [0.01, -0.01], for t : Fin 2. [[0.0004, 0.0], [0.0, 0.0004]], loadings, for t : Fin 2. [0.0], for t : Fin 2. [[0.0025]], [0.2, -0.1], [[0.01, 0.0], [0.0, 0.02]], [[0.25], [0.3]], [1.0, 1.0])

define declared(k : Int) : Real !{} =
    let contexts <- fed_contexts()
    Feedback.log_density(contexts[k], [0.25, 0.3])

property "the declared feedback law is the varying-matrix likelihood of std.statespace" [numbers=float64] forall (k : Int in [0, 1, 2, 3, 4, 5, 6, 7]) =
    expect declared(k) == varying(k) within 1e-12

test "the filter over histories against Gaussian conditioning on each history" [numbers=float64] =
    expect evidence() == 1.0966734095205161343 within 1e-12
    expect command() == 0.16178979554960550840 within 1e-12

# The model as a program over trials: the context of each trial is drawn
# from the law of the first context or from the transition out of the last,
# the cue of the trial is observed from its context, and the feedback of a
# feedback trial is scored by the Kalman evidence of the active memory.
object Context : FinSet 2

program coin(first_cue : Fin 2, second_cue : Fin 2, third_cue : Fin 2, fed : Real[Fin 2]) : Trial -> Trial
    let pi = [[0.9, 0.1], [0.2, 0.8]]
    let phi = [[0.8, 0.2], [0.3, 0.7]]
    let initial = [0.6, 0.4]
    let before <- start()
    marginalize c1 : Context <- Categorical(probs=initial)
        let shown1 = phi[c1]
        observe first_cue <- Categorical(probs=shown1)
        let after1 <- coin_step(real(int(c1)), fed[0], 1.0, before)
        score first_feedback = after1.evidence
        let moved1 = pi[c1]
        marginalize c2 : Context <- Categorical(probs=moved1)
            let shown2 = phi[c2]
            observe second_cue <- Categorical(probs=shown2)
            let after2 <- coin_step(real(int(c2)), fed[1], 1.0, after1)
            score second_feedback = after2.evidence - after1.evidence
            let moved2 = pi[c2]
            marginalize c3 : Context <- Categorical(probs=moved2)
                let shown3 = phi[c3]
                observe third_cue <- Categorical(probs=shown3)
    return int(third_cue)

define coin_weight() : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        coin(0, 0, 1, [0.25, 0.3])

define coin_evidence() : Real !{} =
    let run <- coin_weight()
    return exp(weight_value(run[1]))

test "the program over trials gives the evidence of the filter over histories" [numbers=float64] =
    expect coin_evidence() == 1.0966734095205161343 within 1e-12
```

Heald et al. also derive a more restricted solution for the channel phase, starting from the states and beliefs after the evoking trials. Hold $\Pi$, $a$, and $d$ fixed, omit informative cues and feedback, and start with state means $m_0$ that are independent of the initial context. A matrix read then applies $q_{n+1}=\Pi^\mathsf T q_n$, the motor update with unit input applies $m_{n+1}=a\odot m_n+d$, and a dot product gives the command $u_n=q_n\cdot m_n$. This reproduces SI Eqs. S53–S55.

For instance, take the published coefficients $\Pi_{11}=.99$, $\Pi_{22}=.90$, $a_j=.95$, and $d=(.0075,-.0075)$ with the illustrative starting values $m_0=(1,-1)$ and $q_{0,1}=1/2$ or $1$. The first channel commands for the two starting beliefs are $.086175$ and $.93835$, and as $n$ grows both commands tend to $27/220$. The equality with the channel solution of Heald et al. is exact, but that solution itself approximates the full learner, which can continue to update its parameter statistics in the absence of feedback ([Heald et al., 2021, SI §§2.7 and 5.2.2, Eqs. S53–S55](https://doi.org/10.1038/s41586-021-04129-3)).

```qvr
# The channel phase: q_{n+1} = Pi^T q_n, m_{n+1} = a m_n + d, and the
# command is u_n = q_n . m_n. Pi_11 = .99, Pi_22 = .90, a = .95, d = (.0075, -.0075),
# and m_0 = (1, -1).
define channel_step(transposed : Real[Fin 2, Fin 2], state : Real[Fin 4]) : Real[Fin 4] !{} =
    let q = matmul(transposed, [state[0], state[1]])
    let m = [0.95, 0.95] * [state[2], state[3]] + [0.0075, -0.0075]
    return [q[0], q[1], m[0], m[1]]

define channel(start : Real, n : Int) : Real !{} =
    let pi : Real[Fin 2, Fin 2] = [[0.99, 0.01], [0.1, 0.9]]
    let transposed = for j : Fin 2, i : Fin 2. pi[i, j]
    let first = [start, 1.0 - start, 1.0, -1.0]
    let states <- scan(for k : Fin 1000. int(k), first, state -> k -> channel_step(transposed, state))
    let s = states[n - 1]
    return s[0] * s[2] + s[1] * s[3]

test "channel commands against the closed forms of the channel solution" [numbers=float64] =
    expect channel(0.5, 1) == 0.086175 within 1e-12
    expect channel(1.0, 1) == 0.93835 within 1e-12
    expect channel(0.5, 2) == 0.1560029625 within 1e-12
    expect channel(1.0, 2) == 0.882457675 within 1e-12
    expect channel(0.5, 10) == 0.37101421167847702995 within 1e-12
    expect channel(1.0, 10) == 0.57647879575740495255 within 1e-12
    expect channel(0.5, 1000) == 27.0 / 220.0 within 1e-12
    expect channel(1.0, 1000) == 27.0 / 220.0 within 1e-12
```

The derivation of single-trial learning gives a further conditional readout. Assume zero starting means, negligible retention loss and drift across the channel–feedback–channel triplet (a retention coefficient of one and a drift of zero in the equality), a common signed error $e$, and a common Kalman gain $K$. The predicted change is then $K e\,\gamma_t\cdot\psi_{t+1}$, where the responsibility $\gamma_t$ for updating on the feedback trial and the predicted context $\psi_{t+1}$ on the second channel trial are separate inputs. Their overlap captures the contrast in cue consistency conditional on those vectors, but generating the vectors requires a model of inference ([Heald et al., 2021, SI §5.3, Eqs. S59–S60](https://doi.org/10.1038/s41586-021-04129-3)).

```qvr
# One exposure trial between two channel trials, with zero starting means,
# a = 1, d = 0, a common variance and so a common Kalman gain, feedback .3,
# and the exposure cue 0. The responsibilities come from a program that
# observes the feedback; each context's state moves by its responsibility
# times its gain times its own error.
program feedback(predicted : Real[Fin 2], means : Real[Fin 2], scales : Real[Fin 2], context : Fin 2, y : Real) : Trial -> Trial
    observe context <- Categorical(probs=predicted)
    let mean = means[context]
    let scale = scales[context]
    observe y <- Normal(loc=mean, scale=scale)
    return int(context)

define responsibility(predicted : Real[Fin 2], means : Real[Fin 2], scales : Real[Fin 2], context : Int, y : Real) : Real !{} =
    let run <- answered(predicted, means, scales, context, y)
    return exp(weight_value(run[1]))

define answered(predicted : Real[Fin 2], means : Real[Fin 2], scales : Real[Fin 2], context : Int, y : Real) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        feedback(predicted, means, scales, from_int[Fin 2](context), y)

# The responsibilities of the two contexts for the feedback: the program's
# weight of each context, normalized.
define posterior(predicted : Real[Fin 2], means : Real[Fin 2], scales : Real[Fin 2], y : Real) : Real[Fin 2] !{} =
    let weights <- traverse(for j : Fin 2. int(j), j -> responsibility(predicted, means, scales, j, y))
    return weights / sum(weights)

define cued(transposed : Real[Fin 2, Fin 2], beliefs : Real[Fin 2], cues : Real[Fin 2, Fin 2], cue : Int) : Real[Fin 2] !{} =
    let ahead = matmul(transposed, beliefs)
    let joint = for j : Fin 2. ahead[j] * cues[j, cue]
    return joint / sum(joint)

define single_trial(next_cue : Int) : Real !{} =
    let pi : Real[Fin 2, Fin 2] = [[0.9, 0.1], [0.2, 0.8]]
    let cues : Real[Fin 2, Fin 2] = [[0.8, 0.2], [0.3, 0.7]]
    let transposed = for j : Fin 2, i : Fin 2. pi[i, j]
    let retention = [1.0, 1.0]
    let drift = [0.0, 0.0]
    let r = 0.0025
    let y = 0.3
    let means = [0.0, 0.0]
    let before = sum([0.5, 0.5] * means)
    let predicted <- cued(transposed, [0.5, 0.5], cues, 0)
    let m = retention * means + drift
    let v = retention * retention * [0.04, 0.04] + 0.0004
    let scales = sqrt(v + r)
    let gamma <- posterior(predicted, m, scales, y)
    let gain = v / (v + r)
    let learned = m + gamma * gain * (y - m)
    let next = retention * learned + drift
    let ahead <- cued(transposed, gamma, cues, next_cue)
    let after = sum(ahead * next)
    return after - before

define unequal_posterior() : Real[Fin 2] !{} =
    let pi : Real[Fin 2, Fin 2] = [[0.9, 0.1], [0.2, 0.8]]
    let cues : Real[Fin 2, Fin 2] = [[0.8, 0.2], [0.3, 0.7]]
    let transposed = for j : Fin 2, i : Fin 2. pi[i, j]
    let predicted <- cued(transposed, [0.5, 0.5], cues, 0)
    let scales = sqrt([0.0404, 0.0404] + 0.0025)
    posterior(predicted, [0.1, -0.1], scales, 0.3)

# With zero starting means the feedback cannot tell the contexts apart, and
# the responsibilities equal the predicted law; with means .1 and -.1 they
# are Bayes' rule over the two Gaussian feedback laws.
test "responsibilities against Bayes' rule when the contexts predict different feedback" [numbers=float64] =
    expect unequal_posterior() == [0.9295699045583761, 0.07043009544162396] within 1e-12

test "single-trial learning against K e gamma . psi" [numbers=float64] =
    expect single_trial(0) == 0.19839176041349954393 within 1e-12
    expect single_trial(1) == 0.13270668689380275995 within 1e-12
```

The sticky Chinese restaurant franchise for context transitions and the corresponding franchise for cues give finite categorical prior branches on a finite horizon. Keep the occupied tables, the identities that they serve, and separate counts of considered identities for the cases wherein stickiness overrides an assignment. Each new identity can be represented by the next unused label. This preserves the joint prior on partitions, by induction over table updates. One test of the block below checks the update for one customer, starting from a restaurant with two tables: a new table takes the next slot of its restaurant, and a customer who joins a table adds to its count and ignores the considered context and the override.

```qvr
object Table : FinSet 4
object Menu : FinSet 5
object Flag : FinSet 2

# The state of the sticky franchise for context transitions: the counts of
# the tables of each restaurant, the context that each table serves, the
# number of tables that considered each context, the next unused label, the
# current context, and the contexts so far as a number in base 4. With
# three customers, a restaurant has at most three tables and four labels
# suffice.
record Franchise {counts : Real[Fin 4, Fin 3], dishes : Int[Fin 4, Fin 3], considered : Real[Fin 4], fresh : Int, current : Int, sequence : Int}

# The context before the first trial is 0, and no table is occupied.
define franchise_start() : Franchise !{} =
    return {counts = for r : Fin 4, s : Fin 3. 0.0, dishes = for r : Fin 4, s : Fin 3. 0, considered = [0.0, 0.0, 0.0, 0.0], fresh = 1, current = 0, sequence = 0}

# The laws of one customer's three choices, with alpha = 1, kappa = 2 and
# gamma = .5: the table (3 for a new one), the considered context of a new
# table (4 for a new label), and whether stickiness overrides it.
define tables(state : Franchise) : Real[Fin 4] !{} =
    let counts = state.counts[state.current]
    return [counts[0], counts[1], counts[2], 3.0] / (sum(counts) + 3.0)

define menu(state : Franchise) : Real[Fin 5] !{} =
    let considered = state.considered
    return [considered[0], considered[1], considered[2], considered[3], 0.5] / (sum(considered) + 0.5)

# The state after a customer: the served context becomes current and is
# appended to the sequence. A customer who joins a table ignores the
# considered context and the override.
define seated(state : Franchise, table : Int, dish : Int, override : Int) : Franchise !{} =
    let here = state.current
    let joins = table < 3
    let label = select(dish == 4, state.fresh, min(dish, 3))
    let served = select(joins, state.dishes[here, min(table, 2)], select(override == 1, here, label))
    let slot = int(sum(for s : Fin 3. select(state.counts[here, s] > 0.0, 1.0, 0.0)))
    let counts = for r : Fin 4, s : Fin 3. state.counts[r, s] + select(int(r) == here && ((joins && int(s) == table) || (not joins && int(s) == slot)), 1.0, 0.0)
    let dishes = for r : Fin 4, s : Fin 3. select(int(r) == here && not joins && int(s) == slot, served, state.dishes[r, s])
    let considered = for r : Fin 4. state.considered[r] + select(not joins && int(r) == label, 1.0, 0.0)
    let fresh = state.fresh + select(not joins && dish == 4, 1, 0)
    return {counts = counts, dishes = dishes, considered = considered, fresh = fresh, current = served, sequence = 4 * state.sequence + served}

# Three customers, each choosing a table, a considered context and an
# override from the laws that the earlier customers give, all summed out;
# the sequence of three contexts, numbered 16 a + 4 b + c, is observed.
program franchise(sequence : Fin 64) : Trial -> Trial
    let override = [1.0 / 3.0, 2.0 / 3.0]
    let start <- franchise_start()
    let t1 <- tables(start)
    let m1 <- menu(start)
    marginalize a : Table <- Categorical(probs=t1)
        marginalize da : Menu <- Categorical(probs=m1)
            marginalize oa : Flag <- Categorical(probs=override)
                let one <- seated(start, int(a), int(da), int(oa))
                let t2 <- tables(one)
                let m2 <- menu(one)
                marginalize b : Table <- Categorical(probs=t2)
                    marginalize db : Menu <- Categorical(probs=m2)
                        marginalize ob : Flag <- Categorical(probs=override)
                            let two <- seated(one, int(b), int(db), int(ob))
                            let t3 <- tables(two)
                            let m3 <- menu(two)
                            marginalize c : Table <- Categorical(probs=t3)
                                marginalize dc : Menu <- Categorical(probs=m3)
                                    marginalize oc : Flag <- Categorical(probs=override)
                                        let three <- seated(two, int(c), int(dc), int(oc))
                                        let outcome = for s : Fin 64. select(int(s) == three.sequence, 1.0, 0.0)
                                        observe sequence <- Categorical(probs=outcome)
    return int(sequence)

define weigh_franchise(sequence : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        franchise(from_int[Fin 64](sequence))

define prior() : Real[Fin 64] !{} =
    traverse(for s : Fin 64. int(s), s -> at(s))
where
    define at(sequence : Int) : Real !{} =
        let run <- weigh_franchise(sequence)
        return exp(weight_value(run[1]))

# checks/test_franchise_reference.py derives this law by enumerating every
# seating recursively in exact rational arithmetic.
test "the franchise prior over all 64 sequences against recursive enumeration of every seating" [numbers=float64] =
    expect prior() == [0.4, 0.06666666666666667, 0.028888888888888888, 0.0044444444444444444, 0.0, 0.1037037037037037, 0.007407407407407408, 0.0, 0.0, 0.007407407407407408, 0.044444444444444446, 0.003703703703703704, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.2740740740740741, 0.018518518518518517, 0.003703703703703704, 0.0, 0.0049382716049382715, 0.02962962962962963, 0.0024691358024691358, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0] within 1e-12

# Restaurant 0 with two tables, one customer each, serving contexts 0 and
# 2; contexts 0 and 2 have each been considered once, and 3 is the next
# unused label. The current context is 0.
define two_tables() : Franchise !{} =
    return {counts = for r : Fin 4, s : Fin 3. select(r == 0 && int(s) < 2, 1.0, 0.0), dishes = for r : Fin 4, s : Fin 3. select(r == 0 && int(s) == 1, 2, 0), considered = [1.0, 0.0, 1.0, 0.0], fresh = 3, current = 0, sequence = 2}

# The counts and contexts of the three tables of restaurant 0, then the
# served context, after one customer.
define after_customer(table : Int, dish : Int, override : Int) : Real[Fin 7] !{} =
    let start <- two_tables()
    let next <- seated(start, table, dish, override)
    let counts = next.counts[0]
    let dishes = next.dishes[0]
    return [counts[0], counts[1], counts[2], real(dishes[0]), real(dishes[1]), real(dishes[2]), real(next.current)]

test "a new table takes the next slot of its restaurant and a joining customer adds to its table" =
    expect after_customer(3, 4, 0) == [1.0, 1.0, 1.0, 0.0, 2.0, 3.0, 3.0] within 0
    expect after_customer(3, 4, 1) == [1.0, 1.0, 1.0, 0.0, 2.0, 0.0, 0.0] within 0
    expect after_customer(3, 2, 0) == [1.0, 1.0, 1.0, 0.0, 2.0, 2.0, 2.0] within 0
    expect after_customer(1, 0, 0) == [1.0, 2.0, 0.0, 0.0, 2.0, 0.0, 2.0] within 0
```

The full inference of Heald et al. also learns the continuous dynamics and the cue and transition probabilities, creates contexts in response to evidence, and uses nested sequential Monte Carlo to integrate over feedback that is unavailable to the experimenter. In particular, its motor expression averages weighted states within each particle before averaging over particles. Neither the filter with fixed parameters nor the franchise update thus recovers the fitted motor trajectories, the likelihood, or the latent contextual statistics of the full model ([Heald et al., 2021, SI Eqs. S5–S10 and S37, §§2.7–2.9](https://doi.org/10.1038/s41586-021-04129-3)).

## Logan 1988

Logan's instance theory stores each attended encounter with a stimulus and a goal separately. On the $r$th presentation under consistent mapping, all $n=r-1$ earlier instances of the item race with one another and, in the simulated variant, with an algorithm. With independent timers, per-instance survival $S(t)$, and algorithm survival $S_A(t)$, the minimum finishing time has survival $S_A(t)S(t)^n$, and removing the algorithm gives Eq. A1.

Use a store of traces keyed by item and goal, and use `pool` to count the eligible traces or to multiply their survival terms. The count can be reused across queries of the clock when the eligible traces share a fixed parent law. A count keyed by item alone includes both task interpretations of the item and can be queried separately from the race conditional on the goal. Predicting the frequency estimates of Experiment 5 would require a response model ([Logan, 1988, pp. 495–501 and 509–510, and Appendix A](https://doi.org/10.1037/0033-295X.95.4.492)).

For the exponential case in Appendix A, the combined rate is $\Lambda=\lambda_A+n\lambda_M$, the algorithm wins with probability $\lambda_A/\Lambda$, and the winner is independent of the minimum duration. The same result holds more generally for independent Weibull clocks with a common shape $k$ and a common time origin, using rates $a_i^{-k}$ for scales $a_i$ on the transformed clock $t^k$. Thus, for a winner of class $j$ and a bin $(l,u]$ measured from that origin, the complete finite weight is

$$
\frac{\lambda_j}{\Lambda}
    \left[\exp(-\Lambda l^k)-\exp(-\Lambda u^k)\right].
$$

Here, the rate of the memory class is $n\lambda_M$. Use choice proportional to rate and branch over the time bins, including the survivor mass at a finite deadline where there is one. This derives the finite joint readout from the parameters alone, without the full response record being provided in advance.

```qvr
# Each attended encounter is one trace, keyed by item and goal.
record Instance {item : String, goal : String}

define store() : D.List[Instance] !{} =
    let empty : D.List[Instance] = D.Nil
    let lexical : Instance = {item = "dog", goal = "lexical"}
    let semantic : Instance = {item = "dog", goal = "semantic"}
    let other : Instance = {item = "cat", goal = "lexical"}
    return D.Cons(lexical, D.Cons(semantic, D.Cons(lexical, D.Cons(other, D.Cons(semantic, D.Cons(lexical, empty))))))

# Two memories over the same traces: an instance counts toward a cue when it
# shares the cue's item and goal, or its item alone.
module SameGoal : A.TraceMemory
    export family Trace : Type = Instance
    export family Cue : Type = Instance
    export family Content : Type = Real
    export define zero() : Real !{} =
        return 0.0
    export define match(cue : Instance, trace : Instance) : Real !{} =
        return select(cue.item == trace.item && cue.goal == trace.goal, 1.0, 0.0)
    export define accumulate(total : Real, weight : Real, trace : Instance) : Real !{} =
        return total + weight

module SameItem : A.TraceMemory
    export family Trace : Type = Instance
    export family Cue : Type = Instance
    export family Content : Type = Real
    export define zero() : Real !{} =
        return 0.0
    export define match(cue : Instance, trace : Instance) : Real !{} =
        return select(cue.item == trace.item, 1.0, 0.0)
    export define accumulate(total : Real, weight : Real, trace : Instance) : Real !{} =
        return total + weight

module Eligible = A.Pooled(SameGoal)
module Encountered = A.Pooled(SameItem)

define eligible(cue : Instance) : Real !{} =
    let traces <- store()
    Eligible.read(cue, traces)

define encountered(cue : Instance) : Real !{} =
    let traces <- store()
    Encountered.read(cue, traces)

# Weibull finishing times of common shape 2 from a common origin: scale 1.2
# for the algorithm and 1.5 for each instance. On the clock t^2 the classes
# have rates 1.2^-2 and n 1.5^-2, and the minimum is a Weibull time of shape
# 2 whose rate is their sum.
define rates(n : Real) : Real[Fin 2] !{} =
    return [exp(-2.0 * log(1.2)), n * exp(-2.0 * log(1.5))]

define fastest(n : Real) : Real !{} =
    let r <- rates(n)
    return exp(-0.5 * log(sum(r)))

define edges() : Real[Fin 5] !{} =
    return [0.0, 0.3, 0.6, 1.0, 2.0]

# The restricted readout: the winner by choice proportional to rate, and the
# minimum recorded as the bin that holds it, or as past the deadline of 2.
program respond(rates : Real[Fin 2], scale : Real, winner : Fin 2, time : Real, upper : Real, status : Int) : Trial -> Trial
    let chances = rates / sum(rates)
    observe winner <- Categorical(probs=chances)
    observe time <- Weibull(scale=scale, concentration=2.0) [cens=status, cens_upper=upper]
    return int(winner)

define weighed(rates : Real[Fin 2], scale : Real, winner : Int, time : Real, upper : Real, status : Int) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        respond(rates, scale, from_int[Fin 2](winner), time, upper, status)

# Bin b < 4 is the interval (e_b, e_(b+1)]; bin 4 is the survivor mass past
# the deadline.
define joint(cue : Instance, winner : Int, bin : Int) : Real !{} =
    let n <- eligible(cue)
    let r <- rates(n)
    let scale <- fastest(n)
    let e <- edges()
    let run <- weighed(r, scale, winner, e[min(bin, 4)], e[min(bin + 1, 4)], select(bin == 4, 1, 2))
    return exp(weight_value(run[1]))

# The race itself, as a race of declared clocks of memory_mechanisms.racing:
# the algorithm's Weibull clock of scale 1.2 at position 0, then one Weibull
# clock of scale 1.5 for each of the n eligible instances, all of shape 2.
define instance_clocks(n : Int) : D.Result[O.Problem, D.List[Sampleable[Real]]] !{} =
    let instance <- Race.clock(Laws.WeibullLaw, {shape = 2.0, scale = 1.5})
    case instance
        D.Ok(law) =>
            let laws <- D.replicate[Sampleable[Real]](n, law)
            return D.Ok(laws)
        D.Err(problem) =>
            return D.Err(problem)

define race_clocks(n : Int) : D.Result[O.Problem, D.List[Sampleable[Real]]] !{} =
    let algorithm <- Race.clock(Laws.WeibullLaw, {shape = 2.0, scale = 1.2})
    let instances <- instance_clocks(n)
    case (algorithm, instances)
        (D.Ok(law), D.Ok(rest)) =>
            return D.Ok(D.Cons(law, rest))
        (D.Err(problem), _) =>
            return D.Err(problem)
        (_, D.Err(problem)) =>
            return D.Err(problem)

# The probability that one of the clocks at the given positions finishes
# first within (lower, upper].
define class_mass(laws : D.List[Sampleable[Real]], positions : D.List[Int], lower : Real, upper : Real) : D.Result[O.Problem, Real] !{} =
    D.fold_left[Int, D.Result[O.Problem, Real]](add, D.Ok(0.0), positions)
where
    define add(total : D.Result[O.Problem, Real], position : Int) : D.Result[O.Problem, Real] !{} =
        let term <- Race.finishing[24](laws, position, lower, upper)
        case (total, term)
            (D.Ok(sum), D.Ok(mass)) =>
                return D.Ok(sum + mass)
            (D.Err(problem), _) =>
                return D.Err(problem)
            (_, D.Err(problem)) =>
                return D.Err(problem)

# The probability that the winner's class finishes first within a bin: the
# algorithm is clock 0, and the memory class wins when any of clocks 1 to n
# does.
define raced(cue : Instance, winner : Int, bin : Int) : D.Result[O.Problem, Real] !{} =
    let n <- eligible(cue)
    let e <- edges()
    let count = int(n)
    let race <- race_clocks(count)
    case race
        D.Ok(laws) =>
            if winner == 0 then
                let algorithm <- D.range(0, 1)
                class_mass(laws, algorithm, e[bin], e[bin + 1])
            else
                let memories <- D.range(1, count + 1)
                class_mass(laws, memories, e[bin], e[bin + 1])
        D.Err(problem) =>
            return D.Err(problem)

# Retrieval alone: the probability that the fastest of n instances finishes
# by x, one minus the probability that none of their clocks has finished.
define retrieved(n : Real, x : Real) : D.Result[O.Problem, Real] !{} =
    let instances <- instance_clocks(int(n))
    case instances
        D.Ok(laws) =>
            let left <- Race.unfinished(laws, x)
            case left
                D.Ok(p) =>
                    return D.Ok(1.0 - p)
                D.Err(problem) =>
                    return D.Err(problem)
        D.Err(problem) =>
            return D.Err(problem)

# The probability that no clock of the race has finished by the deadline of 2.
define unfinished(cue : Instance) : D.Result[O.Problem, Real] !{} =
    let n <- eligible(cue)
    let race <- race_clocks(int(n))
    case race
        D.Ok(laws) =>
            Race.unfinished(laws, 2.0)
        D.Err(problem) =>
            return D.Err(problem)

# Whether a race gave a probability within 1e-12 of the expected one.
define close(outcome : D.Result[O.Problem, Real], expected : Real) : Bool !{} =
    case outcome
        D.Ok(p) =>
            return abs(p - expected) <= 1e-12
        D.Err(_) =>
            return false

# Whether two races gave probabilities within 1e-12 of each other.
define agree(first : D.Result[O.Problem, Real], second : D.Result[O.Problem, Real]) : Bool !{} =
    case (first, second)
        (D.Ok(p), D.Ok(q)) =>
            return abs(p - q) <= 1e-12
        _ =>
            return false

define probe() : Instance !{} =
    return {item = "dog", goal = "lexical"}

# The probed item and goal: the dog under the lexical goal.
define probe_counts() : Real[Fin 2] !{} =
    let cue <- probe()
    let n <- eligible(cue)
    let m <- encountered(cue)
    return [n, m]

define probe_joint(winner : Int, bin : Int) : Real !{} =
    let cue <- probe()
    joint(cue, winner, bin)

define probe_raced(winner : Int, bin : Int) : D.Result[O.Problem, Real] !{} =
    let cue <- probe()
    raced(cue, winner, bin)

define probe_unfinished() : D.Result[O.Problem, Real] !{} =
    let cue <- probe()
    unfinished(cue)

define contracted(c : Real, n : Real) : D.Result[O.Problem, Real] !{} =
    retrieved(c * n, 0.7 * exp(-0.5 * log(c)))

test "pool counts the instances of the attended item and goal" =
    expect probe_counts() == [3.0, 5.0] exactly

property "the rate-proportional winner and the binned minimum are the integrated race" [numbers=float64] forall (winner : Int in [0, 1], bin : Int in [0, 1, 2, 3]) =
    expect close(probe_raced(winner, bin), probe_joint(winner, bin))

test "the joint readout against the closed form of Appendix A" [numbers=float64] =
    expect probe_joint(0, 1) == 0.12029988145141371304 within 1e-12
    expect probe_joint(0, 3) == 0.044975177136633411028 within 1e-12
    expect probe_joint(1, 0) == 0.10968680947178270526 within 1e-12
    expect probe_joint(1, 2) == 0.23032194259888032655 within 1e-12
    expect close(probe_unfinished(), 0.0003001851487690368332)

property "multiplying the instances by c contracts retrieval times by c^(-1/k)" [numbers=float64] forall (c : Real in [2.0, 4.0], n : Real in [1.0, 3.0]) =
    expect agree(contracted(c, n), retrieved(n, 0.7))
```

When only the identical Weibull retrieval clocks race, multiplying $n$ by a factor contracts the entire distribution of durations by that factor raised to the power $-1/k$. Appendix A also proposes a broader asymptotic power law, for which a positive lower endpoint alone is insufficient. If a parent distribution has $F(t)=\exp(-1/t)$ near zero, then $1-(1-F(t))^n=p$ for fixed $p$ implies that $t$ is of order $1/\log n$. The exact survival identity holds for this example, while the exact Weibull scaling does not.

Clocks of different shapes generally make the winner dependent on the duration. Truncated-normal fits, adaptive shifts of strategy, and errors under varied mapping do not follow from the restricted joint readout ([Logan, 1988, Appendix A and Experiment 4](https://doi.org/10.1037/0033-295X.95.4.492)).

## References

- Heald, J. B., Lengyel, M., & Wolpert, D. M. (2021). Contextual inference underlies the learning of sensorimotor repertoires. *Nature*, 600, 489–493. [doi:10.1038/s41586-021-04129-3](https://doi.org/10.1038/s41586-021-04129-3)
- Logan, G. D. (1988). Toward an instance theory of automatization. *Psychological Review*, 95(4), 492–527. [doi:10.1037/0033-295X.95.4.492](https://doi.org/10.1037/0033-295X.95.4.492)
