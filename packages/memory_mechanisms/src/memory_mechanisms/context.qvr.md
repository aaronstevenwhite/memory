---
title: "Temporal context"
description: "Drift of a unit-length context vector, as in the temporal context model, each time an item is studied or recalled."
---

Recalling one item from a list favors the items that were studied near it. In the temporal context model ([Howard and Kahana, 2002](https://doi.org/10.1006/jmps.2001.1388)), items are associated with a context that changes gradually as the list is studied, and recalling an item retrieves the context in which it occurred. This module computes the change in context, and it leaves to a client the retrieval competition among items that the model adds to it.

## The drift of context

The context is a vector $c$ of length one. When an item whose input $u$ also has length one is studied or recalled, the context becomes

$$c' = \rho\, c + \beta\, u, \qquad
\rho = \sqrt{1 - \beta^2 + \beta^2 (c^{\top} u)^2} - \beta\, c^{\top} u,$$

where $0 \leq \beta \leq 1$ sets how fast the context changes and $\rho$ is the value for which $c'$ again has length one.

`ContextUpdate` is the signature of a rule that moves a context toward an input at a rate, and `Tcm` is its instance for this equation: `Tcm.drift` computes $c'$ from the context, the input, and $\beta$. The identity $\lVert c' \rVert = 1$ holds when $c$ and $u$ both have length one. `Tcm.drift` does not check either length or the range of $\beta$, and it replaces a negative argument of the square root by zero, a case that cannot arise for unit vectors and $\beta$ in range except through rounding.

A second instance, `Convex`, moves the context by the convex step $c' = (1 - \beta)\, c + \beta\, u$. For nonnegative vectors whose entries sum to one, this step keeps the sum of the entries at one, where `Tcm.drift` keeps the length.

`Trajectory(U)` applies the rule `U` to the rows of a matrix of inputs in order: its `contexts` is a scan from an initial context, and returns the context after each input. Since the state is a real vector, which no finite alphabet enumerates, the recurrence is stated as a scan. `unit` divides a vector by its Euclidean length. The associations between contexts and items can be stored with [`memory_mechanisms.association`](association.qvr.md).

The following block defines `ContextUpdate`, `Tcm`, `Convex`, `Trajectory`, and `unit`.

```qvr
import memory_mechanisms.association as A

#! A rule that moves a context toward an input at a rate.
export signature ContextUpdate
    define drift[n : Nat](context : Real[Fin n], input : Real[Fin n], beta : Real) : Real[Fin n] !{}

#! The renormalized drift of the temporal context model.
export module Tcm : ContextUpdate
    export define drift[n : Nat](context : Real[Fin n], input : Real[Fin n], beta : Real) : Real[Fin n] !{} =
        let overlap <- A.Matrix.match[n](context, input)
        let projected = beta * overlap
        let rho = sqrt(max(0.0, 1.0 - beta * beta + projected * projected)) - projected
        return rho * context + beta * input

#! The convex step toward the input.
export module Convex : ContextUpdate
    export define drift[n : Nat](context : Real[Fin n], input : Real[Fin n], beta : Real) : Real[Fin n] !{} =
        return (1.0 - beta) * context + beta * input

#! The contexts after each of a list of inputs.
export module Trajectory(U : ContextUpdate)
    export define contexts[k : Nat, n : Nat](context : Real[Fin n], inputs : Real[Fin k, Fin n], beta : Real) : Real[Fin k, Fin n] !{} =
        let states <- scan(inputs, context, current -> input -> step(current, input))
        return states
    where
        define step(current : Real[Fin n], input : Real[Fin n]) : Real[Fin n] !{} =
            U.drift[n](current, input, beta)

export define unit[n : Nat](input : Real[Fin n]) : Real[Fin n] !{} =
    let square <- A.Matrix.match[n](input, input)
    return input / sqrt(square)
```

`unit` requires a nonzero vector, since it divides by the length without checking it, and a call on the zero vector stops with the runtime error `div_real divides by zero`. A model in which retrieval can fail must thus say what happens to the context when it does.

## Example

The first test checks one step: if the input is orthogonal to the context and $\beta = 0.6$, then $\rho = \sqrt{1 - 0.36} = 0.8$, so the context $(1, 0)$ with input $(0, 1)$ becomes $(0.8, 0.6)$. The second test studies the inputs $(0, 1)$, $(-1, 0)$, and $(1, 0)$ from the context $(1, 0)$. It checks that `Trajectory(Tcm).contexts` returns exactly the contexts of three successive calls of `Tcm.drift`, and that the last has length one to within $10^{-14}$. A third test checks one convex step, which moves the context $(1, 0)$ a quarter of the way to the input $(0, 1)$.

The two properties check the law of each instance on a grid of values, to within $10^{-12}$: `Tcm` keeps unit vectors at length one for the listed rates in $[0, 1]$, and `Convex` keeps the entries of vectors that sum to one summing to one. They thus support each law at the points of the grid, and the identity $\lVert c' \rVert = 1$ for all unit vectors is the algebra of the previous section.

```qvr
define orthogonal_fixture(index : Int) : Real !{} =
    let next <- Tcm.drift[2]([1.0, 0.0], [0.0, 1.0], 0.6)
    return next[index]

test "an orthogonal retrieval input reinstates context at the prescribed rate" [numbers=float64] =
    expect orthogonal_fixture(0) == 0.8 within 1e-14
    expect orthogonal_fixture(1) == 0.6 within 1e-14

module TcmTrajectory = Trajectory(Tcm)

define studied(index : Int) : Real !{} =
    let states <- TcmTrajectory.contexts[3, 2]([1.0, 0.0], [[0.0, 1.0], [-1.0, 0.0], [1.0, 0.0]], 0.6)
    let first <- Tcm.drift[2]([1.0, 0.0], [0.0, 1.0], 0.6)
    let second <- Tcm.drift[2](first, [-1.0, 0.0], 0.6)
    let third <- Tcm.drift[2](second, [1.0, 0.0], 0.6)
    let last = states[2]
    if index == 0 then
        return sum(abs(states[0] - first)) + sum(abs(states[1] - second)) + sum(abs(last - third))
    else
        return sqrt(sum(last * last))

test "a list of inputs gives the successive contexts, each of length one" [numbers=float64] =
    expect studied(0) == 0.0 within 0
    expect studied(1) == 1.0 within 1e-14

define tcm_length(angle : Real, turn : Real, beta : Real) : Real !{} =
    let next <- Tcm.drift[2]([cos(angle), sin(angle)], [cos(angle + turn), sin(angle + turn)], beta)
    return sqrt(sum(next * next))

define convex_total(share : Real, other : Real, beta : Real) : Real !{} =
    let next <- Convex.drift[3]([share, 1.0 - share, 0.0], [0.0, other, 1.0 - other], beta)
    return sum(next)

define convex_step(index : Int) : Real !{} =
    let next <- Convex.drift[2]([1.0, 0.0], [0.0, 1.0], 0.25)
    return next[index]

test "the convex step moves the context a quarter of the way to the input" [numbers=float64] =
    expect convex_step(0) == 0.75 within 0
    expect convex_step(1) == 0.25 within 0

property "the drift of the temporal context model keeps unit vectors at length one" [numbers=float64] forall (angle : Real in [0, 1, 5/2], turn : Real in [0, 1/2, 3/2, 3], beta : Real in [0, 1/4, 3/5, 1]) =
    expect tcm_length(angle, turn, beta) == 1.0 within 1e-12

property "the convex step keeps the entries summing to one" [numbers=float64] forall (share : Real in [0, 1/3, 1], other : Real in [0, 1/2], beta : Real in [0, 1/4, 1]) =
    expect convex_total(share, other, beta) == 1.0 within 1e-12
```

The next two tests check what `unit` and `Tcm.drift` return. `unit` maps $(3, 4)$ to $(0.6, 0.8)$. `Tcm.drift` from $(1, 0)$ returns $(0, 2)$ for the input $(0, 1)$ at $\beta = 2$ and $(0.8, 1.2)$ for the input $(0, 2)$ at $\beta = 0.6$, and so it checks neither the rate nor the length of the input.

```qvr
define unit_entry(input : Real[Fin 2], index : Int) : Real !{} =
    let scaled <- unit[2](input)
    return scaled[index]

define unchecked_drift(input : Real[Fin 2], beta : Real, index : Int) : Real !{} =
    let next <- Tcm.drift[2]([1.0, 0.0], input, beta)
    return next[index]

test "unit divides a vector by its length" [numbers=float64] =
    expect unit_entry([3.0, 4.0], 0) == 0.6 within 1e-15
    expect unit_entry([3.0, 4.0], 1) == 0.8 within 1e-15

test "drift does not check the rate or the length of the input" [numbers=float64] =
    expect unchecked_drift([0.0, 1.0], 2.0, 0) == 0.0 within 1e-15
    expect unchecked_drift([0.0, 1.0], 2.0, 1) == 2.0 within 1e-15
    expect unchecked_drift([0.0, 2.0], 0.6, 0) == 0.8 within 1e-14
    expect unchecked_drift([0.0, 2.0], 0.6, 1) == 1.2 within 1e-14
```

## References

- Howard, M. W., & Kahana, M. J. (2002). A distributed representation of temporal context. *Journal of Mathematical Psychology*, 46(3), 269–299. [doi:10.1006/jmps.2001.1388](https://doi.org/10.1006/jmps.2001.1388)
