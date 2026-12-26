---
title: "Remembering to act"
description: "Encode a multinomial processing tree for event-based prospective memory and derive the twelve response probabilities across four trial types."
---

In studies of event-based prospective memory, a person performs an ongoing task and must respond differently when a target occurs. [Blondelle et al. (2024)](https://doi.org/10.5334/joc.367) analyze such an experiment with a multinomial processing tree. The ongoing task is to judge whether two colors match, and each trial does or does not contain a target.

Let $P$ be the probability that the person is prepared to respond to a target, $M_1$ and $M_2$ the probabilities of recognizing targets and nontargets as such, and $g$ the probability of guessing that a target is present. The probability of the prospective response is then

$$q = \begin{cases} P\,[M_1 + (1 - M_1)\, g] & \text{target}\\ P\,(1 - M_2)\, g & \text{nontarget.} \end{cases}$$

Let $C_1$ and $C_2$ be the probabilities of detecting that colors match and that they do not, and $c$ the probability of guessing that they match. If the prospective response is not made, the person responds that the colors match with probability

$$b = \begin{cases} C_1 + (1 - C_1)\, c & \text{match}\\ (1 - C_2)\, c & \text{nonmatch.} \end{cases}$$

The three responses thus have probabilities $q$, $(1 - q)\, b$ and $(1 - q)(1 - b)$, which the program `tree` gives as its weight by drawing each branch of the tree and summing it out.

The test gives all twelve probabilities for the four kinds of trial, with $P = 1/2$, $M_1 = M_2 = 3/4$, $g = 0.08$, $C_1 = 0.8$, $C_2 = 0.6$ and $c = 1/2$. For a target trial, for instance, $q = \tfrac12(\tfrac34 + \tfrac14 \cdot 0.08) = 77/200$. The test checks the response law of the tree at this one parameter vector; it does not estimate the parameters or reproduce the fit that the study reports.

```qvr
import std.weights as Weights
import std.math as M
import std.data as D
import interaction as I
import memory_mechanisms.choice as C
import memory_mechanisms.racing as Race
import chronometry as T
import observation as O

object Trial : FinSet 1
object Gate : FinSet 2

family Answer : Type deriving (Eq)
    constructor Intention : Answer
    constructor ColorMatch : Answer
    constructor ColorNonmatch : Answer

family Parameters : Type = {preparation : Real, target_detection : Real, nontarget_detection : Real, target_guess : Real, match_detection : Real, nonmatch_detection : Real, match_guess : Real}

# The position of an answer in the response law: the intention is 0, a
# color match 1 and a color nonmatch 2.
define position(answer : Answer) : Int !{} =
    case answer
        Intention =>
            let intention = 0
            return intention
        ColorMatch =>
            let matched = 1
            return matched
        ColorNonmatch =>
            let unmatched = 2
            return unmatched

# The tree as a program: each branch of the processing tree is a latent
# event, drawn and summed out in turn, and the response is the leaf that the
# drawn branches reach. A prepared person makes the prospective response on
# a target whose status is detected, or on an item whose status is not
# detected and is guessed to be a target; otherwise the response is the
# color report, the detected match or nonmatch or else a guess of "match".
# Whether the drawn branches reach the prospective response, and whether
# they report a color match.
define intends(ready : Int, known : Int, guessing : Int, target : Bool) : Bool !{} =
    let reached = ready == 1 && ((known == 1 && target) || (known == 0 && guessing == 1))
    return reached

define says_match(seen : Int, guessed_match : Int, matches : Bool) : Bool !{} =
    let reported = (seen == 1 && matches) || (seen == 0 && guessed_match == 1)
    return reported

program tree(p : Real, m : Real, g : Real, c : Real, guess : Real, target : Bool, matches : Bool, outcome : Int) : Trial -> Trial
    let prepared = [1.0 - p, p]
    let detected_status = [1.0 - m, m]
    let guessed = [1.0 - g, g]
    let detected = [1.0 - c, c]
    let said = [1.0 - guess, guess]
    marginalize ready : Gate <- Categorical(probs=prepared)
        marginalize known : Gate <- Categorical(probs=detected_status)
            marginalize guessing : Gate <- Categorical(probs=guessed)
                marginalize seen : Gate <- Categorical(probs=detected)
                    marginalize match_guess : Gate <- Categorical(probs=said)
                        let made <- intends(ready, known, guessing, target)
                        let reported <- says_match(seen, match_guess, matches)
                        let leaf = select(made, 0, select(reported, 1, 2))
                        observe outcome <- C.Point(value=leaf)
    return outcome

define weigh_tree(params : Parameters, target : Bool, matches : Bool, outcome : Int) : Int * LogWeight !{} =
    let m = select(target, params.target_detection, params.nontarget_detection)
    let c = select(matches, params.match_detection, params.nonmatch_detection)
    handle score with Weights.weigh[Int] in
        tree(params.preparation, m, params.target_guess, c, params.match_guess, target, matches, outcome)

define responses(params : Parameters, target : Bool, color_matches : Bool, response : Answer) : Real !{} =
    let outcome <- position(response)
    let run <- weigh_tree(params, target, color_matches, outcome)
    return exp(weight_value(run[1]))

# A record of one trial: the kind of trial and the response to it.
record Cell {target : Bool, matches : Bool, response : Answer}

# The tree at the parameters of the example as a source of records.
module Example : I.Recorded
    export family Record : Type = Cell
    export define probability(cell : Cell) : Real !{} =
        let params : Parameters = {preparation = 0.5, target_detection = 0.75, nontarget_detection = 0.75, target_guess = 0.08, match_detection = 0.8, nonmatch_detection = 0.6, match_guess = 0.5}
        responses(params, cell.target, cell.matches, cell.response)

define fixture(target : Bool, matches : Bool, response : Answer) : Real !{} =
    let cell : Cell = {target = target, matches = matches, response = response}
    Example.probability(cell)

test "the four prospective-memory trial cells preserve the complete response law" [numbers=float64] =
    expect fixture(true, true, Intention) == 77.0 / 200.0 within 1e-15
    expect fixture(true, true, ColorMatch) == 1107.0 / 2000.0 within 1e-15
    expect fixture(true, true, ColorNonmatch) == 123.0 / 2000.0 within 1e-15
    expect fixture(true, false, Intention) == 77.0 / 200.0 within 1e-15
    expect fixture(true, false, ColorMatch) == 123.0 / 1000.0 within 1e-15
    expect fixture(true, false, ColorNonmatch) == 123.0 / 250.0 within 1e-15
    expect fixture(false, true, Intention) == 1.0 / 100.0 within 1e-15
    expect fixture(false, true, ColorMatch) == 891.0 / 1000.0 within 1e-15
    expect fixture(false, true, ColorNonmatch) == 99.0 / 1000.0 within 1e-15
    expect fixture(false, false, Intention) == 1.0 / 100.0 within 1e-15
    expect fixture(false, false, ColorMatch) == 99.0 / 500.0 within 1e-15
    expect fixture(false, false, ColorNonmatch) == 99.0 / 125.0 within 1e-15
```

## Smith and Bayen 2004

The original tree of Smith and Bayen uses a common preparatory probability $P$. The probabilities of the intention response are $h_1=P[M_1+(1-M_1)g]$ on targets and $h_0=P(1-M_2)g$ on nontargets. Let $y_1=C_1+(1-C_1)c$ be the probability of a Yes response for color matches and $y_0=(1-C_2)c$ that for nonmatches. Holding the trial type $(x,z)$ and the parameters fixed, the three-response model gives the probabilities

$$
((1-h_x)y_z, (1-h_x)(1-y_z), h_x).
$$

Experiment 4 requires the color response on every trial. Its four-category law retains color within the intention branches, replacing the last cell by $h_x y_z$ and $h_x(1-y_z)$. This law can be represented by returning an ordered record of color and intention from a product of two Bernoulli branches, and summing the last two outcomes recovers the three-category law. The encoding-time and task-importance conditions enter through changes of parameters, which the model does not generate from exposure duration or instructions ([Smith and Bayen, 2004, Figs. 1 and 6, Experiment 4, and Appendix A](https://doi.org/10.1037/0278-7393.30.4.756)).

Appendix A gives inversion formulas for the case in which $M_1=M_2=M$ and the biases are fixed. Then $h_1-h_0=PM$ and $h_0/g+(h_1-h_0)=P$. Recovering $M$ requires $P>0$, and the three-category conditional color probabilities also require a nonzero probability of observing the color response in the relevant cell. The unrestricted branch model can preserve the observable law even though its seven parameters are not identifiable.

Two details of the source bear on the translation. First, the author-uploaded text of Eq. A8 has two $M_1$ subscripts on the nontarget branch, while the prose and Eqs. A9–A10 use $M_2$; the translation follows the definition of the nontarget branch. Second, the expression displayed for the illustration in Eq. 1 sums one hit rate from each of two color conditions. The hit rates per target trial are $.44$ and $.438$ for the two parameter sets, since the color conditions have the same hit probability within a set ([Smith and Bayen, 2004, Eq. 1 and Appendix A](https://doi.org/10.1037/0278-7393.30.4.756)).

## Horn et al. 2011

The multinomial processing tree (MPT) of Horn et al. shares the preparation and target-detection parameters across the color-detection branches. Summing the branch products gives the intention masses $P[M_1+(1-M_1)g]$ on target trials and $P(1-M_2)g$ on nontarget trials. Given no intention response, a match report has probability $C_1+(1-C_1)c$ when the colors match and $(1-C_2)c$ when they differ. These are the parameter translations in the [prospective memory example](prospective.qvr.md), whose test checks the twelve cell probabilities at one illustrative parameter vector and fits no data.

For the constrained fit, set $M_1=M_2$ and the two guessing rates to the values that the study uses. This preserves the three coded cells for each input type, including those of Experiments 2A and 2B after the projection onto coded categories. A difference in response instructions can also affect timing and whether two responses occur, and these observables cannot be recovered from the three-way projection ([Horn et al., 2011, Fig. 1 and appendix](https://doi.org/10.1027/1618-3169/a000091); [Blondelle et al., 2024](https://doi.org/10.5334/joc.367)).

```qvr
# Experiment 4: the same tree, with the color response made on every trial.
# The program draws the branches and observes the ordered record of the
# intention (1 when made) and the color response (1 for a match report).
program both(p : Real, m : Real, g : Real, c : Real, guess : Real, target : Bool, matches : Bool, intention : Int, yes : Int) : Trial -> Trial
    let prepared = [1.0 - p, p]
    let detected_status = [1.0 - m, m]
    let guessed = [1.0 - g, g]
    let detected = [1.0 - c, c]
    let said = [1.0 - guess, guess]
    marginalize ready : Gate <- Categorical(probs=prepared)
        marginalize known : Gate <- Categorical(probs=detected_status)
            marginalize guessing : Gate <- Categorical(probs=guessed)
                let made <- intends(ready, known, guessing, target)
                let made_law = for r : Fin 2. select(int(r) == select(made, 1, 0), 1.0, 0.0)
                observe intention <- Categorical(probs=made_law)
                marginalize seen : Gate <- Categorical(probs=detected)
                    marginalize match_guess : Gate <- Categorical(probs=said)
                        let reported <- says_match(seen, match_guess, matches)
                        let report_law = for r : Fin 2. select(int(r) == select(reported, 1, 0), 1.0, 0.0)
                        observe yes <- Categorical(probs=report_law)
    return intention

define both_run(params : Parameters, target : Bool, matches : Bool, intention : Bool, yes : Bool) : Int * LogWeight !{} =
    let m = select(target, params.target_detection, params.nontarget_detection)
    let c = select(matches, params.match_detection, params.nonmatch_detection)
    handle score with Weights.weigh[Int] in
        both(params.preparation, m, params.target_guess, c, params.match_guess, target, matches, select(intention, 1, 0), select(yes, 1, 0))

define record_mass(params : Parameters, target : Bool, matches : Bool, intention : Bool, yes : Bool) : Real !{} =
    let run <- both_run(params, target, matches, intention, yes)
    return exp(weight_value(run[1]))

# The three-category law pools the two cells of the intention branch.
define pooled(params : Parameters, target : Bool, matches : Bool, response : Answer) : Real !{} =
    let yes <- record_mass(params, target, matches, false, true)
    let no <- record_mass(params, target, matches, false, false)
    let with_yes <- record_mass(params, target, matches, true, true)
    let with_no <- record_mass(params, target, matches, true, false)
    return select(response == Intention, with_yes + with_no, select(response == ColorMatch, yes, no))

define tree_mass(params : Parameters, target : Bool, matches : Bool, response : Answer) : Real !{} =
    responses(params, target, matches, response)

define fitted(p : Real, m : Real) : Parameters !{} =
    return {preparation = p, target_detection = m, nontarget_detection = m, target_guess = 0.1, match_detection = 0.8, nonmatch_detection = 0.65, match_guess = 0.5}

define record_at(p : Real, m : Real, target : Bool, matches : Bool, intention : Bool, yes : Bool) : Real !{} =
    let params <- fitted(p, m)
    record_mass(params, target, matches, intention, yes)

define pooled_at(p : Real, m : Real, target : Bool, matches : Bool, response : Answer) : Real !{} =
    let params <- fitted(p, m)
    pooled(params, target, matches, response)

define tree_at(p : Real, m : Real, target : Bool, matches : Bool, response : Answer) : Real !{} =
    let params <- fitted(p, m)
    tree_mass(params, target, matches, response)

# Appendix A: the difference of the intention masses on target and
# nontarget trials is P M, and P is recovered from the nontarget mass
# P (1 - M) g with g = .1.
define difference(p : Real, m : Real) : Real !{} =
    let h1 <- pooled_at(p, m, true, true, Intention)
    let h0 <- pooled_at(p, m, false, false, Intention)
    return h1 - h0

define recovered(p : Real, m : Real) : Real !{} =
    let h1 <- pooled_at(p, m, true, true, Intention)
    let h0 <- pooled_at(p, m, false, false, Intention)
    return h0 / 0.1 + (h1 - h0)

test "the four color-by-intention cells against exact branch products" [numbers=float64] =
    expect record_at(0.6, 0.7, true, true, false, true) == 0.5058 within 1e-12
    expect record_at(0.6, 0.7, true, true, true, false) == 0.0438 within 1e-12
    expect record_at(0.6, 0.7, true, false, true, true) == 0.07665 within 1e-12
    expect record_at(0.6, 0.7, false, true, false, false) == 0.0982 within 1e-12
    expect record_at(0.6, 0.7, false, false, true, false) == 0.01485 within 1e-12
    expect record_at(0.6, 0.7, false, false, false, true) == 0.17185 within 1e-12

property "pooling the intention cells gives the implemented three-response tree" [numbers=float64] forall (p : Real in [0.3, 0.6, 0.9], target : Bool in [true, false], matches : Bool in [true, false]) =
    expect pooled_at(p, 0.7, target, matches, Intention) == tree_at(p, 0.7, target, matches, Intention) within 1e-12
    expect pooled_at(p, 0.7, target, matches, ColorMatch) == tree_at(p, 0.7, target, matches, ColorMatch) within 1e-12
    expect pooled_at(p, 0.7, target, matches, ColorNonmatch) == tree_at(p, 0.7, target, matches, ColorNonmatch) within 1e-12

property "Appendix A recovers P and M from the intention masses" [numbers=float64] forall (p : Real in [0.3, 0.6, 0.9], m : Real in [0.2, 0.7]) =
    expect difference(p, m) == p * m within 1e-12
    expect recovered(p, m) == p within 1e-12
```

## Strickland et al. 2018

The Prospective Memory Decision Control (PMDC) model of Strickland et al. uses two independent Linear Ballistic Accumulator (LBA) clocks for control trials and adds a third clock for the prospective response on every trial of a PM block. On a given trial, draw the start point $Z_j$ uniformly on $[0,A]$ and the rate $V_j$ normally with mean $v_j$ and standard deviation $s_j$. Starts and rates are independent within and across clocks, conditional on the cell and participant. Clock $j$ reaches its threshold at $(B_j+A-Z_j)/V_j$ if $V_j>0$ and otherwise has no finite finishing time.

Thresholds are set before the stimulus and may vary by block, day, and response accumulator, while the stimulus and target class affect the Gaussian rate parameters. Feedforward control is expressed through these cell parameters. The observed response is the first threshold crossing, and its latency includes the common non-decision shift $t_0$. The original experiments record a single response, with the prospective response replacing the ongoing one. Experiment 1 varies focality, with targets among words only, and Experiment 2 varies importance, with substring targets in both words and nonwords ([Strickland et al., 2018, Figs. 1–2 and Experiments 1–2](https://doi.org/10.1037/rev0000113)).

Let $F_j(t)$ be the probability that clock $j$ has a finite finishing time by decision time $t>0$. With $\Phi$ the standard normal cumulative distribution function and $b_j=B_j+A$, this probability is

$$
F_j(t)=A^{-1}\int_0^A
       \left[1-\Phi\left(\frac{(b_j-z)/t-v_j}{s_j}\right)\right]\,dz.
$$

The mass of winner $j$ with observed latency in $(l,u]$ is the integral of $F'_j(t)\prod_{k\ne j}(1-F_k(t))$ over $(l-t_0,u-t_0]\cap(0,\infty)$. A finite deadline at decision time $d$ leaves the mass $\prod_j(1-F_j(d))$. Without a deadline, the corresponding mass of trials on which no clock finishes is $\prod_j\Phi(-v_j/s_j)$ for the raw Gaussian clocks. If the observable is conditional on a finite response, divide its finite bins by one minus that mass. Conditioning each clock separately on a positive rate would give a different law.

```qvr
# A ballistic clock with threshold b, start range A and Gaussian rate of
# mean v and standard deviation s. Its law is defective: with probability
# Phi(-v / s) the clock never finishes.
distribution Ballistic(threshold : Real, range : Real, mean : Real, sd : Real) [threshold=positive, range=positive, sd=positive] : Real
    define log_density(t : Real) : Real !{} =
        let pi <- M.pi()
        let low = (threshold - range - t * mean) / (t * sd)
        let high = (threshold - t * mean) / (t * sd)
        let bump = 1.0 / sqrt(2.0 * pi)
        return log((mean * (ndtr(high) - ndtr(low)) + sd * bump * (exp(-0.5 * low * low) - exp(-0.5 * high * high))) / range)
    define log_cdf(t : Real) : Real !{} =
        let finished <- reached(threshold, range, mean, sd, t)
        return log(finished)
    define log_ccdf(t : Real) : Real !{} =
        let finished <- reached(threshold, range, mean, sd, t)
        return log(1.0 - finished)

# F(t), written with the upper normal tails so that no term cancels against
# the leading 1 when F(t) is small.
define reached(b : Real, a : Real, v : Real, s : Real, t : Real) : Real !{} =
    let pi <- M.pi()
    let low = (b - a - t * v) / (t * s)
    let high = (b - t * v) / (t * s)
    let bump = 1.0 / sqrt(2.0 * pi)
    return ((b - t * v) * ndtr(-high) - (b - a - t * v) * ndtr(-low) + t * s * bump * (exp(-0.5 * low * low) - exp(-0.5 * high * high))) / a

#! The ballistic clock as a latency law of chronometry. Its parameters are
#! valid when the start range and the rate deviation are positive, the
#! threshold lies above every start point, and the mean rate is finite.
module BallisticLaw : T.LatencyLaw
    record Parameters {threshold : Real, range : Real, mean : Real, sd : Real}
    export family Params : Type = Parameters
    export define law(p : Params) : Sampleable[Real] !{} =
        return Ballistic(threshold=p.threshold, range=p.range, mean=p.mean, sd=p.sd)
    export define valid(p : Params) : Bool !{} =
        let finite <- M.finite(p.mean)
        return p.range > 0.0 && p.threshold > p.range && p.sd > 0.0 && finite

# The race of the ballistic clocks whose rows hold b, v and s, with a common
# start range.
define ballistic_race[n : Nat](clocks : Real[Fin n, Fin 3], range : Real) : D.Result[O.Problem, D.List[Sampleable[Real]]] !{} =
    let none : D.List[Sampleable[Real]] = D.Nil
    let rows = for k : Fin n. 1
    let count = sum(rows)
    let positions <- D.range(0, count)
    let last <- D.fold_left[Int, D.Result[O.Problem, D.List[Sampleable[Real]]]](add, D.Ok(none), positions)
    case last
        D.Ok(reversed) =>
            let laws <- D.reverse[Sampleable[Real]](reversed)
            return D.Ok(laws)
        D.Err(problem) =>
            return D.Err(problem)
where
    define add(sofar : D.Result[O.Problem, D.List[Sampleable[Real]]], k : Int) : D.Result[O.Problem, D.List[Sampleable[Real]]] !{} =
        let made <- Race.clock(BallisticLaw, {threshold = clocks[k, 0], range = range, mean = clocks[k, 1], sd = clocks[k, 2]})
        case (sofar, made)
            (D.Ok(laws), D.Ok(law)) =>
                return D.Ok(D.Cons(law, laws))
            (D.Err(problem), _) =>
                return D.Err(problem)
            (_, D.Err(problem)) =>
                return D.Err(problem)

# The mass of a winner with observed latency in (lo, hi]: the race of
# memory_mechanisms.racing over the decision times, which the shift
# separates from the observed ones.
define won(laws : D.List[Sampleable[Real]], winner : Int, shift : Real, lo : Real, hi : Real) : D.Result[O.Problem, Real] !{} =
    Race.finishing[32](laws, winner, max(lo - shift, 0.0), hi - shift)

# The probability that no clock has finished by observed time x. No clock
# can have finished before the shift.
define waiting(laws : D.List[Sampleable[Real]], shift : Real, x : Real) : D.Result[O.Problem, Real] !{} =
    if x <= shift then
        return D.Ok(1.0)
    else
        Race.unfinished(laws, x - shift)

# Whether a race gave a probability within 1e-12 of the expected one.
define close(outcome : D.Result[O.Problem, Real], expected : Real) : Bool !{} =
    case outcome
        D.Ok(p) =>
            return abs(p - expected) <= 1e-12
        D.Err(_) =>
            return false

# The focal cell of Experiment 1: A = .34, t0 = .13, and (B, v, s) for the
# prospective, word and nonword clocks, with b = B + A.
define focal() : D.Result[O.Problem, D.List[Sampleable[Real]]] !{} =
    let c : Real[Fin 3, Fin 3] = [[1.45, 2.48, 0.39], [1.64, 0.49, 1.49], [1.53, -1.56, 1.08]]
    ballistic_race[3](c, 0.34)

define focal_edges() : Real[Fin 5] !{} =
    return [0.0, 0.3, 0.5, 0.8, 1.2]

# The finite readout: one cell per winner and latency bin, and one for no
# response by the deadline at the last edge.
define focal_mass(winner : Int, bin : Int) : D.Result[O.Problem, Real] !{} =
    let race <- focal()
    let edges <- focal_edges()
    case race
        D.Ok(laws) =>
            won(laws, winner, 0.13, edges[bin], edges[bin + 1])
        D.Err(problem) =>
            return D.Err(problem)

define focal_left() : D.Result[O.Problem, Real] !{} =
    let race <- focal()
    case race
        D.Ok(laws) =>
            waiting(laws, 0.13, 1.2)
        D.Err(problem) =>
            return D.Err(problem)

# Whether the three winners of a bin share the drop, over the bin, in the
# probability that no clock has finished, to within 1e-12.
define focal_drop(bin : Int) : Bool !{} =
    let race <- focal()
    let edges <- focal_edges()
    case race
        D.Ok(laws) =>
            let a <- won(laws, 0, 0.13, edges[bin], edges[bin + 1])
            let b <- won(laws, 1, 0.13, edges[bin], edges[bin + 1])
            let c <- won(laws, 2, 0.13, edges[bin], edges[bin + 1])
            let before <- waiting(laws, 0.13, edges[bin])
            let after <- waiting(laws, 0.13, edges[bin + 1])
            case (a, b, c, before, after)
                (D.Ok(x), D.Ok(y), D.Ok(z), D.Ok(s), D.Ok(t)) =>
                    return abs(x + y + z - (s - t)) <= 1e-12
                _ =>
                    return false
        D.Err(_) =>
            return false

property "the winners of a bin share the drop in the probability that no clock has finished" [numbers=float64] forall (bin : Int in [1, 2, 3]) =
    expect focal_drop(bin)

test "PMDC focal-cell masses against the definition of the clocks" [numbers=float64] =
    expect close(focal_mass(0, 2), 0.84322940640082671438)
    expect close(focal_mass(1, 2), 0.053206270673535241528)
    expect close(focal_mass(2, 2), 0.00012128088644520412221)
    expect close(focal_mass(0, 1), 0.017840548778609678535)
    expect close(focal_mass(1, 3), 0.0028019149174395784391)
    expect close(focal_mass(2, 3), 0.000037573410988822939265)
    expect close(focal_left(), 0.0004821859618237660928)
```

Strickland et al. specify the Gaussian rates and the race in the article and its supplement, but they leave implicit how the numerical likelihood treats the case wherein every rate is nonpositive. `run` can take the integrated race masses as finite branches marked with their winner and time bin. This preserves the joint binned law, and thus categorical hits, misses, false alarms, and accuracy, given the binning, the parameters, and the convention for unfinished trials. The package has no native continuous LBA likelihood or sampler, and so the masses must be integrated by the caller ([Strickland et al., 2018, Fig. 1 and Experiment 1 Model Analysis](https://doi.org/10.1037/rev0000113)).

The same readout applies to three of the models that Strickland et al. fit: (i) the most flexible model, which they refer to as the top model, with rates allowed to differ across blocks on nontarget trials; (ii) PMDC, with those rates held fixed for matched nontarget stimuli and response accumulators; and (iii) the reduced recovery model with $s_j=1$. The posterior interventions replace thresholds by their control values, equate selected ongoing-task rates on target trials to their nontarget values, or average the prospective thresholds or rates across PM blocks. These are interventions on the inputs of the model.

Strickland et al. report that the fits of constrained PMDC were visually similar to those of the top model, while the information criterion favored the top model in both experiments. The recovery checks in the supplement concern the chosen generating values, trial counts, and priors. Recovery of the full model showed greater uncertainty for the rate variances, and fixing those variances improved the recovery of some mean rates. Allowing non-decision time to vary weakened the focality contrast in thresholds and removed the nonword increase in Experiment 1. These comparisons leave three alternatives outside the assessed model: serial checking, within-trial feedback between accumulators, and a separate failure to retrieve or initiate the intention ([Strickland et al., 2018, Tables 2 and 7, SI Tables 3–5 and 10, Figs. 2–4, 9, 12, 19, and 23](https://doi.org/10.1037/rev0000113)).

For instance, take the rounded estimates for focal targets in Experiment 1, with $A=.34$, $t_0=.13$, and $(B,v,s)$ equal to $(1.11,2.48,.39)$, $(1.30,.49,1.49)$, and $(1.19,-1.56,1.08)$ for the prospective, word, and nonword responses, respectively. In the latency bin $(.5,.8]$ seconds, the joint masses of the three responses are $.8432294064$, $.0532062707$, and $.0001212809$, and their sum equals the change over the bin in the probability that no clock has finished. The values use one parameter vector assembled from reported summaries and do not use the published posteriors of the participants.


## Heathcote et al. 2015

Heathcote et al. fit Delay Theory to the two ongoing-task responses on retained nontarget trials. For the Linear Ballistic Accumulator (LBA), use the two-clock readout derived under [Prospective Memory Decision Control](#strickland-et-al-2018), conditional on the fitted stimulus class, block, participant, and any response-specific or order effects. Set the boundary to $b_j=B_j+A_j$ and add $T_{\rm er}$ to the winning time. The variants selected for Experiments 1 and 2 use a common $A$.

In the instruction contrast of Tables 5–6, the LBA changes the response-specific boundaries before the trial, so that the same parameter change affects both word and nonword stimuli. These inputs preserve the probabilities of the ongoing choice and of the bins of response time (RT), given the same convention for trials on which no clock finishes. Holding mean rates fixed across blocks captures the selected restriction, though the LBA selected for Experiment 2 still allows the rate variance of the correct accumulator to change with the demands of prospective memory (PM) ([Heathcote et al., 2015, pp. 387–389, 394–400, Tables 2 and 4–6](https://doi.org/10.1037/a0038952)).

```qvr
# Delay Theory with two clocks: A = .5, Ter = .25, s = 1, rates (2.2, .6)
# for a word and (.7, 2.0) for a nonword. The block sets the thresholds
# before the trial.
signature Block
    define thresholds() : Real[Fin 2] !{}

module Control : Block
    export define thresholds() : Real[Fin 2] !{} =
        return [0.9, 1.0]

module Prospective : Block
    export define thresholds() : Real[Fin 2] !{} =
        return [1.1, 1.2]

define ongoing(module B : Block, word : Bool) : D.Result[O.Problem, D.List[Sampleable[Real]]] !{} =
    let threshold <- B.thresholds()
    let rates = select(word, [2.2, 0.6], [0.7, 2.0])
    let clocks = for k : Fin 2, p : Fin 3. select(p == 0, threshold[k] + 0.5, select(p == 1, rates[k], 1.0))
    ballistic_race[2](clocks, 0.5)

# Two winners times the bins (.25, .6], (.6, .9] and (.9, 1.5], and no
# response by 1.5: cell 3 j + i is winner j in bin i, and cell 6 is no
# response.
define delay_mass(module B : Block, word : Bool, cell : Int) : D.Result[O.Problem, Real] !{} =
    let race <- ongoing(B, word)
    let edges = [0.25, 0.6, 0.9, 1.5]
    let bin = cell % 3
    case race
        D.Ok(laws) =>
            if cell == 6 then
                waiting(laws, 0.25, 1.5)
            else
                won(laws, cell / 3, 0.25, edges[bin], edges[bin + 1])
        D.Err(problem) =>
            return D.Err(problem)

define delay_total(module B : Block, word : Bool) : D.Result[O.Problem, Real] !{} =
    let start : D.Result[O.Problem, Real] = D.Ok(0.0)
    let cells <- D.range(0, 7)
    D.fold_left[Int, D.Result[O.Problem, Real]](add, start, cells)
where
    define add(total : D.Result[O.Problem, Real], cell : Int) : D.Result[O.Problem, Real] !{} =
        let mass <- delay_mass(B, word, cell)
        case (total, mass)
            (D.Ok(sum), D.Ok(m)) =>
                return D.Ok(sum + m)
            (D.Err(problem), _) =>
                return D.Err(problem)
            (_, D.Err(problem)) =>
                return D.Err(problem)

property "the binned readout of each block and stimulus is a complete law" [numbers=float64] forall (word : Bool in [true, false]) =
    expect close(delay_total(Control, word), 1.0)
    expect close(delay_total(Prospective, word), 1.0)

test "Delay Theory masses against the definition of the clocks" [numbers=float64] =
    expect close(delay_mass(Control, true, 1), 0.48786151858175721863)
    expect close(delay_mass(Control, true, 5), 0.047221734735472415149)
    expect close(delay_mass(Control, false, 4), 0.42709994954804830738)
    expect close(delay_mass(Prospective, true, 0), 0.062863466322499496004)
    expect close(delay_mass(Prospective, false, 6), 0.13072362265595743447)
    expect close(delay_mass(Prospective, false, 2), 0.094554462947296059885)
```

The two fits support a similar role for threshold adjustment in these tasks, with some dependence on the choice of model for non-decision time. Both fitted specifications concern ongoing-task responses. To recover PM hits and misses, one also needs a process for the prospective response, as in PMDC ([Heathcote et al., 2015, pp. 384–386, 393–396 and 404–405](https://doi.org/10.1037/a0038952)).

## References

- Blondelle, G., Quaglino, V., Gounden, Y., Dethoor, A., Duclos, H., & Hainselin, M. (2024). I won’t forget to do it if it’s important: A multinomial processing tree analysis of social importance and monetary reward on event-based prospective memory. *Journal of Cognition*, 7(1), 43. [doi:10.5334/joc.367](https://doi.org/10.5334/joc.367)
- Heathcote, A., Loft, S., & Remington, R. W. (2015). Slow down and remember to remember! A delay theory of prospective memory costs. *Psychological Review*, 122(2), 376–410. [doi:10.1037/a0038952](https://doi.org/10.1037/a0038952)
- Horn, S. S., Bayen, U. J., Smith, R. E., & Boywitt, C. D. (2011). The multinomial model of prospective memory: Validity of ongoing-task parameters. *Experimental Psychology*, 58(3), 247–255. [doi:10.1027/1618-3169/a000091](https://doi.org/10.1027/1618-3169/a000091)
- Smith, R. E., & Bayen, U. J. (2004). A multinomial model of event-based prospective memory. *Journal of Experimental Psychology: Learning, Memory, and Cognition*, 30(4), 756–777. [doi:10.1037/0278-7393.30.4.756](https://doi.org/10.1037/0278-7393.30.4.756)
- Strickland, L., Loft, S., Remington, R. W., & Heathcote, A. (2018). Racing to remember: A theory of decision control in event-based prospective memory. *Psychological Review*, 125(6), 851–887. [doi:10.1037/rev0000113](https://doi.org/10.1037/rev0000113)
