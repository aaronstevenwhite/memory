---
title: "Associations between cues and contents"
description: "Cue-weighted sums over stored traces, outer-product association matrices, and the binary attractor network of Hopfield (1982) for storing and completing patterns."
---

A model of memory must say what a cue retrieves from a memory that holds many traces. In a large class of models, the cue retrieves a sum of the stored contents in which each content is weighted by the match between its trace and the cue. This module states that sum in two ways: (i) as a memory of traces of any type, read by a sum over the stored traces; and (ii) as an associative store, read by a cue, whose instances are a list of keyed traces and a matrix that accumulates the traces as they are stored. It then specializes the matrix to the binary attractor network of [Hopfield (1982)](https://doi.org/10.1073/pnas.79.8.2554).

## Sums over traces

Let $t_1, \ldots, t_N$ be the traces, $m(q, t)$ the match between a cue $q$ and a trace $t$, and $v(t)$ the content of $t$. The cue-weighted sum is

$$E(q) = \sum_{i=1}^{N} m(q, t_i)\, v(t_i).$$

`TraceMemory` is the signature of such a memory: its families are the traces, the cues and the contents, and its operations are the zero of the sum, `match`, and `accumulate`, which adds one weighted trace to a running total. Since an instance supplies `accumulate`, the content may be a number, a vector or a record of several quantities, and a trace may be of any type, such as a record that keeps an identifier for each occurrence. `Pooled(M)` gives, for an instance `M`, the read `Pooled(M).read`, which computes $E(q)$ as a left fold over a list of traces, so the terms are added from the first trace to the last.

The read neither normalizes the weights nor restricts their sign, and an empty list returns the zero of the instance. When the traces are numerical vectors of one length, [`memory_mechanisms.traces.echo`](traces.qvr.md#the-echo-in-minerva-2) computes a sum of the same form over the rows of a matrix.

## Association matrices

Suppose that trace $i$ has a key $k_i \in \mathbb{R}^m$, a content $v_i \in \mathbb{R}^n$ and a gain $g_i$, and that the match is the inner product of the key and the cue. The sum then factors through a single $n \times m$ matrix $B$, since

$$E(q) = \sum_i g_i\, v_i\, (k_i^{\top} q) = B q, \qquad B = \sum_i g_i\, v_i k_i^{\top}.$$

`AssociativeStore` is the signature of a store read by a match between key and cue. Its families are keys of length $m$, contents of length $n$ and memories, and its operations are `empty`, `bind`, `read`, `match`, `combine` and `weigh`. Every instance must satisfy superposition: binding $k$ to $v$ with gain $g$ adds $g\,(k^{\top} c)\, v$ to every later read with cue $c$,

$$\mathrm{read}(\mathrm{bind}(s, k, v, g), c) = \mathrm{read}(s, c) + g\,(k^{\top} c)\, v.$$

The signature states the law in its `equations` block, so Quivers checks it for every instance when the instance is loaded. Since the keys, contents and gains are real, the law is tested at generated values rather than at every value.

`Matrix` is the instance that holds $B$. `Matrix.bind` adds one term $g\, v k^{\top}$ to a matrix, and `Matrix.read` computes $Bq$. `bind` takes the matrix, the key, the content and the gain, in that order, so the key indexes the columns of the matrix and the content indexes its rows. `Matrix.match` is the inner product of two vectors of one length. The dimension parameters make the type checker reject a key or cue whose length differs from the number of columns, and a content whose length differs from the number of rows. `Traces` is the instance that keeps every binding as a keyed trace and reads it with `Pooled`, so the two instances compute the same sum in the two ways of the factorization above.

The matrix has a fixed size however many traces are stored, but the individual traces cannot in general be recovered from it. The match may also be $\phi(k)^{\top} \phi(q)$ for a fixed function $\phi$, in which case the caller passes $\phi(k)$ and $\phi(q)$ in place of $k$ and $q$.

The following block defines the two signatures, `Pooled`, and the instances `Matrix` and `Traces`.

```qvr
import std.data as D
import std.weights as Weights

#! A memory of traces of any type, read by the sum of the contents of the
#! traces weighted by their match with the cue.
export signature TraceMemory
    family Trace : Type
    family Cue : Type
    family Content : Type
    define zero() : Content !{}
    define match(cue : Cue, trace : Trace) : Real !{}
    define accumulate(total : Content, weight : Real, trace : Trace) : Content !{}

#! The read of a trace memory: a left fold over the stored traces.
export module Pooled(M : TraceMemory)
    export define read(cue : M.Cue, traces : D.List[M.Trace]) : M.Content !{} =
        let start <- M.zero()
        D.fold_left[M.Trace, M.Content](add, start, traces)
    where
        define add(total : M.Content, trace : M.Trace) : M.Content !{} =
            let weight <- M.match(cue, trace)
            M.accumulate(total, weight, trace)

#! A store read by a match between key and cue, under superposition.
export signature AssociativeStore
    family Key[m : Nat] : Type
    family Value[n : Nat] : Type
    family Memory[n : Nat, m : Nat] : Type
    define empty[n : Nat, m : Nat]() : Memory[n, m] !{}
    define bind[n : Nat, m : Nat](store : Memory[n, m], key : Key[m], value : Value[n], gain : Real) : Memory[n, m] !{}
    define read[n : Nat, m : Nat](store : Memory[n, m], cue : Key[m]) : Value[n] !{}
    define match[m : Nat](key : Key[m], cue : Key[m]) : Real !{}
    define combine[n : Nat](left : Value[n], right : Value[n]) : Value[n] !{}
    define weigh[n : Nat](weight : Real, value : Value[n]) : Value[n] !{}
    equations
        superposition : read(bind(s, k, v, g), c) = combine(read(s, c), weigh(g, weigh(match(k, c), v)))

#! The outer-product matrix: one n x m matrix however many traces are stored.
export module Matrix : AssociativeStore
    export family Key[m : Nat] : Type = Real[Fin m]
    export family Value[n : Nat] : Type = Real[Fin n]
    export family Memory[n : Nat, m : Nat] : Type = Real[Fin n, Fin m]
    export define empty[n : Nat, m : Nat]() : Real[Fin n, Fin m] !{} =
        return for i : Fin n, j : Fin m. 0.0
    export define bind[n : Nat, m : Nat](store : Real[Fin n, Fin m], key : Real[Fin m], value : Real[Fin n], gain : Real) : Real[Fin n, Fin m] !{} =
        return for i : Fin n, j : Fin m. store[i, j] + gain * value[i] * key[j]
    export define read[n : Nat, m : Nat](store : Real[Fin n, Fin m], cue : Real[Fin m]) : Real[Fin n] !{} =
        return for i : Fin n. sum over j : Fin m. store[i, j] * cue[j]
    export define match[m : Nat](key : Real[Fin m], cue : Real[Fin m]) : Real !{} =
        return sum(key * cue)
    export define combine[n : Nat](left : Real[Fin n], right : Real[Fin n]) : Real[Fin n] !{} =
        return left + right
    export define weigh[n : Nat](weight : Real, value : Real[Fin n]) : Real[Fin n] !{} =
        return weight * value

#! One binding kept as a trace.
export family Keyed[n : Nat, m : Nat] : Type = {key : Real[Fin m], value : Real[Fin n], gain : Real}

#! The list of keyed traces: every binding kept, read by a sum over them.
export module Traces : AssociativeStore
    export family Key[m : Nat] : Type = Real[Fin m]
    export family Value[n : Nat] : Type = Real[Fin n]
    export family Memory[n : Nat, m : Nat] : Type = D.List[Keyed[n, m]]
    export define empty[n : Nat, m : Nat]() : D.List[Keyed[n, m]] !{} =
        return D.Nil
    export define bind[n : Nat, m : Nat](store : D.List[Keyed[n, m]], key : Real[Fin m], value : Real[Fin n], gain : Real) : D.List[Keyed[n, m]] !{} =
        return D.Cons({key = key, value = value, gain = gain}, store)
    export define read[n : Nat, m : Nat](store : D.List[Keyed[n, m]], cue : Real[Fin m]) : Real[Fin n] !{} =
        D.fold_left[Keyed[n, m], Real[Fin n]](add, for i : Fin n. 0.0, store)
    where
        define add(total : Real[Fin n], trace : Keyed[n, m]) : Real[Fin n] !{} =
            return total + trace.gain * sum(trace.key * cue) * trace.value
    export define match[m : Nat](key : Real[Fin m], cue : Real[Fin m]) : Real !{} =
        return sum(key * cue)
    export define combine[n : Nat](left : Real[Fin n], right : Real[Fin n]) : Real[Fin n] !{} =
        return left + right
    export define weigh[n : Nat](weight : Real, value : Real[Fin n]) : Real[Fin n] !{} =
        return weight * value
```

## Binary attractor networks

In the network of Hopfield (1982), a pattern is a vector of zeros and ones over $n$ units. Storing the patterns $v^{1}, \ldots, v^{P}$ gives the symmetric weights

$$T_{ij} = \begin{cases} \sum_p (2 v^{p}_i - 1)(2 v^{p}_j - 1) & i \neq j\\ 0 & i = j. \end{cases}$$

`Hopfield.store` adds one pattern to a weight matrix: it centers the pattern to $\pm 1$, binds the centered pattern to itself with `Matrix.bind`, and sets the diagonal of the result to zero. It thus clears any nonzero diagonal in the matrix it is given, and it does not check that the entries of the pattern are 0 or 1. Clearing the diagonal breaks superposition, so the network is not an instance of `AssociativeStore`. Its own law follows from the equation above: on a matrix with a zero diagonal, storing a binary pattern $v$ with centered form $\tilde v$ changes the field at every cue $c$ by $(\tilde v^{\top} c)\, \tilde v - c$, the superposed term less the self-coupling that the zero diagonal removes, and a property below checks this.

During retrieval, Hopfield's units are updated one at a time. `Hopfield.update_site` computes the field $\sum_j T_{ij} v_j$ for every unit and, for each unit that the Boolean vector `chosen` selects, sets the unit to 1 if its field is above its threshold and to 0 if its field is below. A unit whose field equals its threshold keeps its value, a case that Hopfield's update rule leaves open. Selecting a single unit gives the asynchronous update of the source. Selecting several updates them all from the same fields, which is a synchronous update and a different dynamics.

`Hopfield.settle` runs the asynchronous dynamics on a schedule of sites: it folds `update_site` over the schedule, one site per attempt, and returns the final state. On a fixed schedule the dynamics is deterministic, so a fold states it. With sites drawn at random it is a Markov chain over the $2^n$ binary states, and a program states it for any $n$ by drawing each site with `marginalize` and settling on the drawn schedule. The program `drawn_settle` in the examples below does so for three attempts.

## Examples

The first two tests check that the two computations of the cue-weighted sum agree on one case. With keys $(1, 2)$ and $(-1, 1)$, contents $(2, -1)$ and $(0, 3)$, gains $1$ and $1/2$, and cue $(1, -1)$, the matches are $-1$ and $-2$, and the sum is $-(2, -1) - (0, 3) = (-2, -2)$. `Matrix.read` returns this vector from the matrix that two calls of `Matrix.bind` build, and `Pooled` returns it from the two traces as records of a key, a content and a gain. The agreement for all keys, contents and cues follows from the factorization above, and the law of `AssociativeStore` checks superposition for each instance.

The third test illustrates pattern completion. A network that stores $(1, 1, 0)$ has $T_{21} = 1$, so from the state $(1, 0, 0)$ with thresholds of zero the second unit has field 1 and is set to 1, which restores the stored pattern.

The first block below defines `Hopfield`, followed by three tests. The second block pins two behaviors that the signatures permit, and states the law of `Hopfield.store`. On the weights that store $(1, 1, 0)$, updating every site of $(1, 0, 1)$ in one call gives $(0, 0, 0)$, while settling on the schedule of sites 1, 2 and 3 gives $(0, 0, 1)$, so selecting several sites is a synchronous update with a different result from Hopfield's asynchronous one. `Hopfield.store` also accepts the pattern $(0.5, 1)$, whose half entry is centered to zero, so that the stored matrix is zero.

```qvr
#! The binary attractor network of Hopfield (1982).
export module Hopfield
    #! Equation 2: add the centered pattern's outer product, zero the diagonal.
    export define store[n : Nat](weights : Real[Fin n, Fin n], bits : Real[Fin n]) : Real[Fin n, Fin n] !{} =
        let centered = 2.0 * bits - 1.0
        let delta <- Matrix.bind[n, n](weights, centered, centered, 1.0)
        let diagonal = diag(0.0 * bits + 1.0)
        return select(diagonal == 1.0, 0.0, delta)

    #! Equation 1 at the chosen sites, keeping a bit whose field is at threshold.
    export define update_site[n : Nat](weights : Real[Fin n, Fin n], bits : Real[Fin n], threshold : Real[Fin n], chosen : Bool[Fin n]) : Real[Fin n] !{} =
        let field <- Matrix.read[n, n](weights, bits)
        let replacement = select(field > threshold, 1.0, select(field < threshold, 0.0, bits))
        return select(chosen, replacement, bits)

    #! Asynchronous updates on a schedule of sites, one site per attempt.
    export define settle[n : Nat, k : Nat](weights : Real[Fin n, Fin n], bits : Real[Fin n], threshold : Real[Fin n], schedule : Int[Fin k]) : Real[Fin n] !{} =
        fold(schedule, bits, state -> site -> attempt(state, site))
    where
        define attempt(state : Real[Fin n], site : Int) : Real[Fin n] !{} =
            update_site[n](weights, state, threshold, for j : Fin n. int(j) == site)

define association_fixture(index : Int) : Real !{} =
    let start <- Matrix.empty[2, 2]()
    let first <- Matrix.bind[2, 2](start, [1.0, 2.0], [2.0, -1.0], 1.0)
    let second <- Matrix.bind[2, 2](first, [-1.0, 1.0], [0.0, 3.0], 0.5)
    let result <- Matrix.read[2, 2](second, [1.0, -1.0])
    return result[index]

test "binding and contraction sum contributions from two overlapping cues" [numbers=float64] =
    expect association_fixture(0) == -2.0 within 1e-14
    expect association_fixture(1) == -2.0 within 1e-14

family Stored : Type = {key : Real[Fin 2], value : Real[Fin 2], gain : Real}

module StoredTraces : TraceMemory
    export family Trace : Type = Stored
    export family Cue : Type = Real[Fin 2]
    export family Content : Type = Real[Fin 2]
    export define zero() : Real[Fin 2] !{} =
        return [0.0, 0.0]
    export define match(cue : Real[Fin 2], trace : Stored) : Real !{} =
        return sum(trace.key * cue)
    export define accumulate(total : Real[Fin 2], weight : Real, trace : Stored) : Real[Fin 2] !{} =
        return total + weight * trace.gain * trace.value

module PooledTraces = Pooled(StoredTraces)

define pooled_fixture(index : Int) : Real !{} =
    let first : Stored = {key = [1.0, 2.0], value = [2.0, -1.0], gain = 1.0}
    let second : Stored = {key = [-1.0, 1.0], value = [0.0, 3.0], gain = 0.5}
    let result <- PooledTraces.read([1.0, -1.0], D.Cons(first, D.Cons(second, D.Nil)))
    return result[index]

define keyed_fixture(index : Int) : Real !{} =
    let start <- Traces.empty[2, 2]()
    let first <- Traces.bind[2, 2](start, [1.0, 2.0], [2.0, -1.0], 1.0)
    let second <- Traces.bind[2, 2](first, [-1.0, 1.0], [0.0, 3.0], 0.5)
    let result <- Traces.read[2, 2](second, [1.0, -1.0])
    return result[index]

test "a sum over the stored traces equals the readout of their association matrix" [numbers=float64] =
    expect pooled_fixture(0) == -2.0 within 1e-14
    expect pooled_fixture(1) == -2.0 within 1e-14
    expect keyed_fixture(0) == -2.0 within 1e-14
    expect keyed_fixture(1) == -2.0 within 1e-14

define hopfield_fixture(index : Int) : Real !{} =
    let memory <- Hopfield.store[3]([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], [1.0, 1.0, 0.0])
    let result <- Hopfield.update_site[3](memory, [1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [false, true, false])
    return result[index]

test "a single asynchronously selected bit completes the stored pattern" [numbers=float64] =
    expect hopfield_fixture(0) == 1.0 within 1e-14
    expect hopfield_fixture(1) == 1.0 within 1e-14
    expect hopfield_fixture(2) == 0.0 within 1e-14
```

```qvr
define stored_pattern() : Real[Fin 3, Fin 3] !{} =
    Hopfield.store[3]([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], [1.0, 1.0, 0.0])

define synchronous(index : Int) : Real !{} =
    let memory <- stored_pattern()
    let result <- Hopfield.update_site[3](memory, [1.0, 0.0, 1.0], [0.0, 0.0, 0.0], [true, true, true])
    return result[index]

define asynchronous(index : Int) : Real !{} =
    let memory <- stored_pattern()
    let result <- Hopfield.settle[3, 3](memory, [1.0, 0.0, 1.0], [0.0, 0.0, 0.0], [0, 1, 2])
    return result[index]

define fractional_pattern(row : Int, column : Int) : Real !{} =
    let memory <- Hopfield.store[2]([[0.0, 0.0], [0.0, 0.0]], [0.5, 1.0])
    let entries = memory[row]
    return entries[column]

test "several chosen sites update together, unlike one site at a time" [numbers=float64] =
    expect synchronous(0) == 0.0 within 0
    expect synchronous(1) == 0.0 within 0
    expect synchronous(2) == 0.0 within 0
    expect asynchronous(0) == 0.0 within 0
    expect asynchronous(1) == 0.0 within 0
    expect asynchronous(2) == 1.0 within 0

test "a pattern entry of one half is centered to zero and stores nothing" [numbers=float64] =
    expect fractional_pattern(0, 0) == 0.0 within 0
    expect fractional_pattern(0, 1) == 0.0 within 0
    expect fractional_pattern(1, 0) == 0.0 within 0
    expect fractional_pattern(1, 1) == 0.0 within 0

define hopfield_sides(a : Real, b : Real, cue : Real) : Real[Fin 3] * Real[Fin 3] !{} =
    let before <- stored_pattern()
    let after <- Hopfield.store[3](before, [a, b, 1.0])
    let left <- Matrix.read[3, 3](after, [cue, 1.0, -1.0])
    let field <- Matrix.read[3, 3](before, [cue, 1.0, -1.0])
    let centered = 2.0 * [a, b, 1.0] - 1.0
    let right = field + sum(centered * [cue, 1.0, -1.0]) * centered - [cue, 1.0, -1.0]
    return (left, right)

define agree3(sides : Real[Fin 3] * Real[Fin 3]) : Real !{} =
    return max(abs(sides[0] - sides[1]))

define hopfield_gap(a : Real, b : Real, cue : Real) : Real !{} =
    let sides <- hopfield_sides(a, b, cue)
    agree3(sides)

property "storing a pattern adds its superposed term less the self-coupling" [numbers=float64] forall (a : Real in [0, 1], b : Real in [0, 1], cue : Real in [-2, 0, 1]) =
    expect hopfield_gap(a, b, cue) == 0.0 within 1e-12

# The dynamics with each attempted site drawn uniformly: three attempts on
# a network of n units, a site drawn afresh among the n for each, and the
# state reached compared with a target state; `reached` is observed as one
# when the two agree.
object Attempts : FinSet 1
object ResponsePosition : Int

program drawn_settle[n : Nat](weights : Real[Fin n, Fin n], bits : Real[Fin n], target : Real[Fin n], reached : Fin 2) : Attempts -> ResponsePosition
    let sites = normalize(for i : Fin n. 1.0)
    let threshold = for i : Fin n. 0.0
    marginalize first : n <- Categorical(probs=sites)
        marginalize second : n <- Categorical(probs=sites)
            marginalize third : n <- Categorical(probs=sites)
                let state <- Hopfield.settle(weights, bits, threshold, [int(first), int(second), int(third)])
                let agree = prod(for i : Fin n. select(state[i] == target[i], 1.0, 0.0))
                let law = [1.0 - agree, agree]
                observe reached <- Categorical(probs=law)
    let position = int(reached)
    return position

define drawn_weight[n : Nat](weights : Real[Fin n, Fin n], bits : Real[Fin n], target : Real[Fin n]) : Int * LogWeight !{} =
    handle score with Weights.weigh[Int] in
        drawn_settle[n](weights, bits, target, from_int[Fin 2](1))

define drawn(target : Real[Fin 3]) : Real !{} =
    let memory <- Hopfield.store[3]([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], [1.0, 1.0, 0.0])
    let run <- drawn_weight[3](memory, [1.0, 0.0, 1.0], target)
    return exp(weight_value(run[1]))

define drawn_four(target : Real[Fin 4]) : Real !{} =
    let memory <- Hopfield.store[4](for i : Fin 4, j : Fin 4. 0.0, [1.0, 1.0, 0.0, 0.0])
    let run <- drawn_weight[4](memory, [1.0, 0.0, 1.0, 1.0], target)
    return exp(weight_value(run[1]))

# From (1, 0, 1) on the weights that store (1, 1, 0), 6 of the 27 schedules
# reach the stored pattern, 13 reach (0, 0, 1), 7 reach (1, 0, 0) and 1
# stays at (1, 0, 1). `checks/test_settle_references.py` enumerates the
# schedules at both sizes.
test "attempts at drawn sites reach the stored pattern on six schedules in twenty-seven" [numbers=float64] =
    expect drawn([1.0, 1.0, 0.0]) == 0.2222222222222222 within 1e-15
    expect drawn([0.0, 0.0, 1.0]) == 0.48148148148148145 within 1e-15
    expect drawn([1.0, 0.0, 0.0]) == 0.25925925925925924 within 1e-15
    expect drawn([1.0, 0.0, 1.0]) == 0.037037037037037035 within 1e-15
    expect drawn([0.0, 0.0, 0.0]) == 0.0 within 0

# From (1, 0, 1, 1) on the weights that store (1, 1, 0, 0), 37 of the 64
# schedules reach (0, 0, 1, 1) and the other 27 leave the state unchanged.
test "attempts at drawn sites among four units" [numbers=float64] =
    expect drawn_four([0.0, 0.0, 1.0, 1.0]) == 0.578125 within 1e-15
    expect drawn_four([1.0, 0.0, 1.0, 1.0]) == 0.421875 within 1e-15
    expect drawn_four([1.0, 1.0, 0.0, 0.0]) == 0.0 within 0
```

## Binary attractor associations

For each stored binary pattern $v_i$, translate both the key and the value to $2v_i-1$. Encode by an outer product with unit gain and then set the diagonal to zero, as in Equation 2 of [Hopfield (1982)](https://doi.org/10.1073/pnas.79.8.2554). The read is the postsynaptic field $Bv$ for the current binary state $v$. On an asynchronous attempt, only the selected site changes, according to the sign of its field relative to its threshold (Equation 1), and the implementation retains the old bit when the field equals the threshold.

On a fixed schedule of site attempts and away from ties, this preserves the entire trajectory of binary states. A distribution over schedules preserves the induced distribution over trajectories if both representations use the same clock law. The first test of [this module](#examples) stores one pattern and fixes the first attempted site. The physical clock, clipped synapses, and the asymmetric extension to sequences are outside that check.

## References

- Hopfield, J. J. (1982). Neural networks and physical systems with emergent collective computational abilities. *Proceedings of the National Academy of Sciences*, 79(8), 2554–2558. [doi:10.1073/pnas.79.8.2554](https://doi.org/10.1073/pnas.79.8.2554)
