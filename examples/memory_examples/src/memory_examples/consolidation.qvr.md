---
title: "Synaptic cascades and systems consolidation"
description: "Checked reductions of the synaptic cascade of Fusi, Drew, and Abbott (2005) and of the simplified consolidation model of McClelland, McNaughton, and O'Reilly (1995)."
---

A claim that a published model of consolidation reduces to the operations of `memory_mechanisms` can be checked only for a stated variant, with its state, its parameters and the observation fixed. This page works two rows of the coverage table for [consolidation and neural mechanisms](../../../../packages/memory_mechanisms/src/memory_mechanisms/coverage/consolidation.qvr.md): the synaptic cascade of [Fusi et al. (2005)](https://doi.org/10.1016/j.neuron.2005.02.001), stated as a weighted relation over the states of a synapse, and the simplified model of Complementary Learning Systems of [McClelland et al. (1995)](https://doi.org/10.1037/0033-295X.102.3.419), taken from [`memory_mechanisms.forgetting`](../../../../packages/memory_mechanisms/src/memory_mechanisms/forgetting.qvr.md#two-stores). Each section gives the derivation and then the block that tests it, and the tests check the stated values at the parameters beside them without fitting either model to data.

## Fusi et al. 2005

In the synaptic cascade of Fusi et al., a state $(\sigma,i)$ contains the expressed sign of a synapse and its metaplastic depth. On a positive attempt, a weak synapse at depth $i$ switches to the most plastic level of the strong sign with probability $q_i$, and a strong synapse at depth $i$ moves one level deeper with probability $p_i^+$ where a deeper level exists. The remaining probability is allocated to no change. Negative attempts implement the complementary transitions with the parameters that Fusi et al. give.

Two states with the same sign can have different switch probabilities, and so strength alone fails to preserve the joint kernel of the response and the next state. Explicit weighted branches on the full depth state give the same trajectory conditional on a finite schedule of attempts. For several conditionally independent synapses, the product kernel gives the joint occupancy, and the projection onto efficacy yields the corresponding cohort readout.

Fusi et al. assume random candidate events at mean rate $r$ (p. 600). Taking these as Poisson, with the mixture of attempt signs represented by the transition matrix $P$, the row vector of state probabilities evolves with generator $r(P-I)$. A computation over a finite number of attempts approximates the marginal at a fixed time by the Poisson mixture up to a cutoff $K$, with omitted mass $\Pr[N_r(t)>K]$. Exact integration over attempt times and the map from neural state to behavior remain separate questions ([Fusi et al., 2005, Fig. 2 and Experimental Procedures](https://doi.org/10.1016/j.neuron.2005.02.001)).

The following block states cascades of four levels as a weighted relation over the eight states of a synapse, read by a word of attempts, for an uncompensated cascade with $f_+ = f_- = 1/2$ and a compensated one with $f_+ = 0.6$. The value $0.6$ is chosen here, and the unbalanced cases of Fusi et al. use $0.625$ and $0.75$. The compensated cascade uses $x = 1/3$, also chosen here, since at the $x = 1/2$ of Fusi et al. the rate $f_+ = 0.6$ would give a deepening probability of 1.5 at the first level of the weak cascade.

The block has two tests and three properties, which compare values in double precision to within $10^{-12}$. The first property checks that one attempt of each sign, mixed by $f_+$ and $f_-$, gives the rate of Eqs. 4 to 6. The second property checks that the kernel keeps the equilibrium of each cascade, and the first test checks the occupancies after storage by potentiation and the attempts $-, +, -, -, +$ from equilibrium against the occupancy jumps of Eqs. 7 to 12. Fusi et al. apply those equations once, at the storage of the tracked memory, and applying them at each later attempt is an extension made on this page. The third property and the second test compare the Poisson mixture over at most 30 attempts of mean count 3, whose omitted tail has mass below $5 \times 10^{-21}$, with the matrix exponential of the generator $3(P - I)$ applied to the stored state.

```qvr
import std.strings as S
import memory_mechanisms.forgetting as F

# Cascades of four levels. A synapse's state is its level in the weak
# cascade (0 to 3) or in the strong cascade (4 to 7).
signature Cascade
    define rates() : Real[Fin 2] !{}
    define switching() : Real[Fin 4] !{}
    define deepening(potentiate : Bool) : Real[Fin 4] !{}

# q_i = x^(i - 1), q_n = x^(n - 1) / (1 - x), and
# p_i = (f_other / f_own) x^i / (1 - x), with no deepening from the last level.
define powers(x : Real) : Real[Fin 4] !{} =
    return cumprod([1.0, x, x, x])

define switched(x : Real) : Real[Fin 4] !{} =
    let w <- powers(x)
    return for i : Fin 4. select(i == 3, w[i] / (1.0 - x), w[i])

define deeper(x : Real, ratio : Real) : Real[Fin 4] !{} =
    let w <- powers(x)
    return for i : Fin 4. select(i == 3, 0.0, ratio * x * w[i] / (1.0 - x))

module Uncompensated : Cascade
    export define rates() : Real[Fin 2] !{} =
        return [0.5, 0.5]
    export define switching() : Real[Fin 4] !{} =
        switched(0.5)
    export define deepening(potentiate : Bool) : Real[Fin 4] !{} =
        deeper(0.5, 1.0)

# The compensated cascade uses f+ = 0.6 and x = 1/3, both chosen here. The
# unbalanced cascades of Fusi et al. use f+ = 0.625 and 0.75, and their
# x = 1/2 with f+ = 0.6 would give a deepening probability of 1.5 at the
# first level of the weak cascade.
module Compensated : Cascade
    export define rates() : Real[Fin 2] !{} =
        return [0.6, 0.4]
    export define switching() : Real[Fin 4] !{} =
        switched(1.0 / 3.0)
    export define deepening(potentiate : Bool) : Real[Fin 4] !{} =
        deeper(1.0 / 3.0, select(potentiate, 0.4 / 0.6, 0.6 / 0.4))

# The kernel of one attempt, column `from` holding the law of the next
# state. A synapse of the other sign switches to level 0 of the attempted
# sign with probability q at its level; a synapse of the attempted sign
# moves one level deeper with probability p at its level, which is zero at
# the last level.
define kernel(module C : Cascade, potentiate : Bool) : Real[Fin 8, Fin 8] !{} =
    let q <- C.switching()
    let p <- C.deepening(potentiate)
    let switches = for from : Fin 8. (int(from) >= 4) != potentiate
    let level = for from : Fin 8. select(int(from) >= 4, int(from) - 4, int(from))
    let chance = for from : Fin 8. select(switches[from], q[level[from]], p[level[from]])
    let landing = for from : Fin 8. select(switches[from], select(potentiate, 4, 0), int(from) + 1)
    return for to : Fin 8, from : Fin 8. select(int(to) == landing[from], chance[from], 0.0) + select(to == from, 1.0 - chance[from], 0.0)

# Each weak level holds f- / 4 and each strong level f+ / 4 at equilibrium.
define equilibrium(module C : Cascade) : Real[Fin 8] !{} =
    let f <- C.rates()
    return for s : Fin 8. select(int(s) >= 4, f[0], f[1]) / 4.0

define mixed(module C : Cascade) : Real[Fin 8, Fin 8] !{} =
    let f <- C.rates()
    let up <- kernel(C, true)
    let down <- kernel(C, false)
    return f[0] * up + f[1] * down

# The cascade as a weighted relation over its eight states, read by a word
# of attempts: p potentiates and m depresses. The initial weights are the
# law of the starting state, and the final weights a readout of the last.
object Attempt : {p, m}

relation cascade [algebra=markov]
    input Attempt
    state at[k : 0..8]
    for k : 0..8
        initial at[k] [weight=start[k]]
        final at[k] [weight=readout[k]]
    for a : Attempt, j : 0..8, k : 0..8
        arc at[k] -> at[j] [labels=(a), weight=move[a, j, k]]

define cascade_weights(module C : Cascade, readout : Real[Fin 8]) : cascade.Weights !{} =
    let up <- kernel(C, true)
    let down <- kernel(C, false)
    let start <- equilibrium(C)
    return {start = start, readout = readout, move = [up, down]}

# Storage of the tracked memory by potentiation, then the attempts
# -, +, -, -, + from equilibrium: the occupancy of state s is the weight of
# the word with the readout of s.
define occupied(module C : Cascade, s : Int) : Real !{} =
    let lim <- S.limits()
    let w <- cascade_weights(C, for k : Fin 8. select(int(k) == s, 1.0, 0.0))
    cascade.weight(cascade.tape0("pmpmmp"), w, lim)

# Poisson attempts of mean count 3 after storage, as the mixture over at most
# 30 attempts; the omitted tail has mass below 5e-21.
define clocked(module C : Cascade) : Real[Fin 8] !{} =
    let up <- kernel(C, true)
    let p <- mixed(C)
    let start <- equilibrium(C)
    let stored = matmul(up, start)
    let later <- scan(for k : Fin 30. int(k), stored, f -> k -> matmul(p, f))
    let counts = for k : Fin 31. real(int(k))
    let poisson = exp(counts * log(3.0) - 3.0 - lgamma(counts + 1.0))
    let paths = for k : Fin 31, s : Fin 8. select(k == 0, stored[s], later[max(int(k) - 1, 0), s])
    return matmul(poisson, paths)

define strong(f : Real[Fin 8]) : Real !{} =
    return sum(for s : Fin 8. select(int(s) >= 4, f[s], 0.0))

define balanced(module C : Cascade, s : Int) : Real !{} =
    let p <- mixed(C)
    let e <- equilibrium(C)
    let next = matmul(p, e)
    return next[s] - e[s]

# The right sides of Eqs. 4 to 6 of Fusi et al., divided by the rate r,
# written level by level: level 1 of a cascade is entered from every level
# of the other cascade, a deeper level from the level above it, and the
# last level is left only by a switch.
define flow(module C : Cascade, occupancy : Real[Fin 8]) : Real[Fin 8] !{} =
    let f <- C.rates()
    let q <- C.switching()
    let up <- C.deepening(true)
    let down <- C.deepening(false)
    let from_weak = sum(for j : Fin 4. q[j] * occupancy[int(j)])
    let from_strong = sum(for j : Fin 4. q[j] * occupancy[int(j) + 4])
    let strong = for s : Fin 8. int(s) >= 4
    let level = for s : Fin 8. select(int(s) >= 4, int(s) - 4, int(s))
    let own = for s : Fin 8. select(strong[s], f[0], f[1])
    let other = for s : Fin 8. select(strong[s], f[1], f[0])
    let deepen = for s : Fin 8. select(strong[s], up[level[s]], down[level[s]])
    let above = for s : Fin 8. select(strong[s], up[max(level[s] - 1, 0)], down[max(level[s] - 1, 0)])
    let switched_in = for s : Fin 8. select(strong[s], from_weak, from_strong)
    let entering = for s : Fin 8. select(level[s] == 0, own[s] * switched_in[s], own[s] * above[s] * occupancy[max(int(s) - 1, 0)])
    let leaving = for s : Fin 8. select(level[s] == 3, other[s] * q[level[s]], own[s] * deepen[s] + other[s] * q[level[s]]) * occupancy[s]
    return entering - leaving

# The generator applied to the occupancy that is concentrated on state s.
define generator_gap(module C : Cascade, s : Int) : Real !{} =
    let p <- mixed(C)
    let point = for k : Fin 8. select(int(k) == s, 1.0, 0.0)
    let identity = for i : Fin 8, j : Fin 8. select(i == j, 1.0, 0.0)
    let rates <- flow(C, point)
    return max(abs(matmul(p - identity, point) - rates))

property "one attempt of each sign, mixed by f+ and f-, is the rate of Eqs. 4 to 6" [numbers=float64] forall (s : Int in [0, 1, 2, 3, 4, 5, 6, 7]) =
    expect generator_gap(Uncompensated, s) == 0.0 within 1e-15
    expect generator_gap(Compensated, s) == 0.0 within 1e-15

property "the weighted branches keep the equilibrium of each cascade" [numbers=float64] forall (s : Int in [0, 1, 2, 3, 4, 5, 6, 7]) =
    expect balanced(Uncompensated, s) == 0.0 within 1e-12
    expect balanced(Compensated, s) == 0.0 within 1e-12

define occupancies(module C : Cascade) : Real[Fin 8] !{} =
    traverse(for s : Fin 8. int(s), s -> occupied(C, s))

test "storage by the jumps of Eqs. 7 to 12, applied again at each later attempt as an extension of Fusi et al." [numbers=float64] =
    expect occupancies(Uncompensated) == [0.0, 0.294921875, 0.039459228515625, 0.092376708984375, 0.4033203125, 0.005859375, 0.062713623046875, 0.101348876953125] within 1e-12
    expect occupancies(Compensated) == [0.0, 0.22869354265101866, 0.07750850988162374, 0.10466566961337194, 0.28537988577283274, 0.04292028654168572, 0.12062465803144448, 0.14020744750802275] within 1e-12

# The strong occupancy and the occupancy of the first weak level.
define clocked_summary(module C : Cascade) : Real[Fin 2] !{} =
    let f <- clocked(C)
    let s <- strong(f)
    return [s, f[0]]

# The occupancy at time 1 under Poisson attempts of rate 3 is the matrix
# exponential of the generator 3 (P - I) applied to the stored state.
define generated(module C : Cascade) : Real[Fin 8] !{} =
    let up <- kernel(C, true)
    let p <- mixed(C)
    let start <- equilibrium(C)
    let identity = for i : Fin 8, j : Fin 8. select(i == j, 1.0, 0.0)
    return matmul(expm(3.0 * (p - identity)), matmul(up, start))

define clocked_at(module C : Cascade, s : Int) : Real !{} =
    let f <- clocked(C)
    return f[s]

define generated_at(module C : Cascade, s : Int) : Real !{} =
    let f <- generated(C)
    return f[s]

property "the truncated Poisson mixture is the matrix exponential of the generator" [numbers=float64] forall (s : Int in [0, 1, 2, 3, 4, 5, 6, 7]) =
    expect clocked_at(Uncompensated, s) == generated_at(Uncompensated, s) within 1e-12
    expect clocked_at(Compensated, s) == generated_at(Compensated, s) within 1e-12

test "Poisson attempts against the matrix exponential of the generator" [numbers=float64] =
    expect clocked_summary(Uncompensated) == [0.57931835157691677682, 0.13433530280952415935] within 1e-12
    expect clocked_summary(Compensated) == [0.6447009223952909767, 0.10149924858504427574] within 1e-12
```

## McClelland et al. 1995

A separate fit by McClelland et al. uses scalar hippocampal and cortical strengths $H$ and $S$ with initial values in $[0,1]$, hippocampal and cortical decay rates $D_h$ and $D_c$, and a consolidation gain $C$ equal to the learning rate times the reinstatement rate. The discrete update printed in their Eqs. 3–5 is

$$
H'=(1-D_h)H,\qquad
S'=(1-D_c-CH)S+CH .
$$

One step of this update has the affine form of `update` in [`memory_mechanisms.motor`](../../../../packages/memory_mechanisms/src/memory_mechanisms/motor.qvr.md), applied to the vector $(H,S)$ with retention $(1-D_h,1-D_c-CH)$, sensitivity $(0,C)$, and scalar input $H$. Since the cortical retention depends on the current $H$, the retention vector must be recomputed before each step, and so `adapt`, which holds retention fixed over a schedule, does not express the trajectory. The update is thus the `advance` of `Complementary` in `memory_mechanisms.forgetting`, which recomputes the retention on each day. On our reading of Eq. 8, a lesion sets $H=0$ and preserves $S$.

For a single evaluation, given replay up to the selected lesion time and a fixed test delay, hippocampal retrieval succeeds with probability $R_h H$, cortical retrieval on the fallback branch succeeds with probability $R_c S$, and a guess after both fail is correct with probability $b_p$. The finite readout shared by these branches is $R_hH+(1-R_hH)[R_cS+(1-R_cS)b_p]$, which is Eqs. 6–9. Matching the state and administering the lesion at the same step preserves the state trajectory and the conditional response probability.

The following block runs `Complementary` through `Course`, which gives the strengths and the readout after two intervals with the first store intact or removed between them. Its test uses the parameters of the [Kim and Fanselow (1992)](https://doi.org/10.1126/science.1585183) row of Table 1 of McClelland et al. (their Fig. 1b), read out with $R_h = R_c = 1$ and $b_p = 0$. The measure of that study is the share of time spent freezing, and the source gives no $b_p$ for this row. At those parameters, for a lesion or a sham operation on days 1, 7, 14, and 28 and a test seven days later, it checks the cortical strength and the readout against the closed form for the cortical strength, to within $10^{-12}$ in double precision. The test thus checks Eqs. 3 to 9 at the parameters of Table 1, and the curves printed in Fig. 1b are not reproduced exactly. Read off the figure, both curves agree with the computed values at days 1 and 7, and at day 28 the computed values are lower by about $.05$. The tests of `memory_mechanisms.forgetting` check another row of the same table.

```qvr
module Course = F.Course(F.Complementary)

# The Kim and Fanselow (1992) row of Table 1 of McClelland et al.: the
# hippocampal decay D_h, the consolidation rate C, the cortical decay D_c,
# and the starting strengths S_h(0) and S_c(0), with R_h = R_c = 1. The
# measure is the share of time spent freezing. The source gives no b_p for
# this row, and its Fig. 1b curve for a lesion on day 1 is near the 0.056
# that the memory term alone gives, so the page uses b_p = 0.
define kim_fanselow() : F.Simplified !{} =
    return {hippocampal_decay = 0.05, transfer = 0.04, cortical_decay = 0.011, hippocampus = 0.8, cortex = 0.03, hippocampal_recall = 1.0, cortical_recall = 1.0, guess = 0.0}

# Kim and Fanselow lesioned on day 1, 7, 14 or 28 after conditioning, or
# gave a sham operation, and tested seven days after surgery.
define test_delay() : Int !{} =
    return 7

define cortex(lesion : Int, sham : Bool) : Real !{} =
    let p <- kim_fanselow()
    let delay <- test_delay()
    let state <- Course.strengths(p, lesion, delay, sham)
    return state[1]

define freezing(lesion : Int, sham : Bool) : Real !{} =
    let p <- kim_fanselow()
    let delay <- test_delay()
    Course.tested(p, lesion, delay, sham)

define days() : Int[Fin 4] !{} =
    return [1, 7, 14, 28]

define cortex_curve(sham : Bool) : Real[Fin 4] !{} =
    let lesions <- days()
    traverse(lesions, lesion -> cortex(lesion, sham))

define freezing_curve(sham : Bool) : Real[Fin 4] !{} =
    let lesions <- days()
    traverse(lesions, lesion -> freezing(lesion, sham))

test "the Kim and Fanselow (1992) row of Table 1 at lesions on days 1, 7, 14 and 28 and a test seven days later" [numbers=float64] =
    expect cortex_curve(false) == [0.056186796840005, 0.18001479255486347, 0.2589293512936153, 0.3155801296298383] within 1e-12
    expect cortex_curve(true) == [0.21036714012447744, 0.2797739291278307, 0.3225884025179478, 0.3446858161719378] within 1e-12
    expect freezing_curve(false) == [0.056186796840005, 0.18001479255486347, 0.2589293512936153, 0.3155801296298383] within 1e-12
    expect freezing_curve(true) == [0.6294539980913855, 0.5607629163846669, 0.507148718761882, 0.43175525395213105] within 1e-12
```

This translation concerns the recurrence for expected cortical strength that McClelland et al. print for the simplified model. A stochastic trajectory of individually replayed episodes, the backpropagation simulations, and an account of the detail that remains after hippocampal damage each make additional commitments ([McClelland et al., 1995, Fig. 14 and Eqs. 3–9](https://doi.org/10.1037/0033-295X.102.3.419)).

## References

- Fusi, S., Drew, P. J., & Abbott, L. F. (2005). Cascade models of synaptically stored memories. *Neuron*, 45(4), 599–611. [doi:10.1016/j.neuron.2005.02.001](https://doi.org/10.1016/j.neuron.2005.02.001)
- Kim, J. J., & Fanselow, M. S. (1992). Modality-specific retrograde amnesia of fear. *Science*, 256(5057), 675–677. [doi:10.1126/science.1585183](https://doi.org/10.1126/science.1585183)
- McClelland, J. L., McNaughton, B. L., & O’Reilly, R. C. (1995). Why there are complementary learning systems in the hippocampus and neocortex: Insights from the successes and failures of connectionist models of learning and memory. *Psychological Review*, 102(3), 419–457. [doi:10.1037/0033-295X.102.3.419](https://doi.org/10.1037/0033-295X.102.3.419)
