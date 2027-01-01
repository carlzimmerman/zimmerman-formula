# LCC24 frozen criteria: one even slice at a singular point, in Lean

2026-12-31. Written before any Lean file of this lane. **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; a0 does not enter; footings never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

The [action on record](../../closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md) has an even clock: each moment is a slice that expands at the same rate everywhere, around a lone body trace K = 0. [ECS1](../ECS1_even_clock_at_singular_places/FROZEN_CRITERIA.md) asks by numbers what such slices do at a singular place p that light can leave. This lane asks what can be **proved**: without a word about p the equation leaves more than one slice at a moment, and one added line, **the rule** (p counts as part of the slice, so it never pulls on it), leaves exactly one.

**Flat space-time.** A slice is a graph t = f(x) with |grad f| < 1. K = 0 reads div A(grad f) = 0, A(v) = v / sqrt(1 - |v|^2). p is one event, at the centre at t = 0. For a round slice r^2 f' / sqrt(1 - f'^2) is the **pull** of p on the slice. A0 = Int_0^oo ds / sqrt(1 + s^4).

**The rule in the equation:** it holds tested with every smooth function of bounded reach, also one that is not zero at p. **Without the rule:** only with those that are zero at p (if the slice passes p).

**Not blind.** The proofs were sketched by hand before this page. A0 = 1.8540746773... and the shape of the hanging slices are known from ECS1, section 3.

## 2. Targets

Each is to be a Lean theorem about objects written out in the file, with no content hidden in a hypothesis.

**A. Flat, round, exact.**

| | statement | what it will NOT mean |
|---|---|---|
| A1 | f has a slope below one in size for r > 0 and d/dr [r^2 f'/sqrt(1 - f'^2)] = 0 there: then there is exactly one number C, the pull, with r^2 f'/sqrt(1 - f'^2) = C for all r > 0; f' = C/sqrt(r^4 + C^2); and with f -> T far away f(r) = T - Int_r^oo C/sqrt(s^4 + C^2) ds | nothing about slices that are not round |
| A2 | at the centre f -> T - sign(C) sqrt(abs C) A0, and 0 < A0 < oo | not that p is reached in a curved space-time |
| A3 | C = 0 exactly when f = T everywhere. With the rule there is for every T exactly one round even slice | not that the rule is true of nature |
| A4 | for T > 0 exactly one round even slice ends on p. Its pull is (T/A0)^2 > 0, and f(r) < r for all r > 0 | not that such a slice comes about in a collapse |
| A5 | without the rule the round even slices with far time T > 0 are exactly two | not that there are only two when slices need not be round |

**B. Flat, any shape, any number of points.** E is any real inner product space of finite dimension above zero, or three-dimensional space.

| | statement | what it will NOT mean |
|---|---|---|
| B1 | A is strictly monotone on the open unit ball | |
| B2 | for abs v < 1, abs w <= 1: sqrt(1 - w^2) <= sqrt(1 - v^2) - A(v).(w - v), strict if w is not v | |
| B3 | two slices, each continuous, with a slope below one in size except at finitely many points, that both obey the equation **with the rule** and come together far away, are equal. To be derived from tests with smooth functions of bounded reach, with a cut-off, without any assumed rate of decay if that can be done | nothing about curved space-times; nothing about slices that do not come together far away |
| B4 | a slice that obeys the rule has the largest volume: for every competitor g with slopes of size at most one that comes together with f far away, Int [sqrt(1 - (grad g)^2) - sqrt(1 - (grad f)^2)] <= 0, and = 0 only for g = f | not that nature picks the largest volume |

**C. Curved round slices with matter, moment by moment.** s > 0 is the length along the slice, R(s) > 0 the area radius, V(s) >= 0 the bending squared plus the matter, N the clock's rate: (R^2 N')' = R^2 V N, N -> 1 far away.

| | statement | what it will NOT mean |
|---|---|---|
| C1 | two rates on the same slice that are bounded near s = 0 and have R^2 N' -> 0 there are equal | the slice is given. Nothing is said on whether the next slice exists or how it meets p |
| C2 | such a rate has 0 <= N <= 1 and never falls outward | |
| C3 | without the condition at s = 0 it is not unique: in flat space N = 1 - c/s for every c | |
| C4 | (optional) any shape, abstractly: a coercive bounded form has exactly one rate (Lax and Milgram) | not that the form of a given curved slice is coercive |

**D. Sabotage.** A file of altered statements whose opposite is proved in Lean: a wrong sign, the closed ball in B1, C1 without its condition at s = 0, A4 with the wrong power, B3 without the rule.

**Beyond the brief, if they come out** (reported as extras, no target fails for want of them): the round slices of A put into three-dimensional space, with the equation tested there giving -4 pi C phi(p); the equation as the trace of the bending of the graph; C1 in any shape; a bracket for A0 in numbers.

## 3. What would count as a failure

- A target without a proof is reported as not proved. One that turns out false is reported as false, with the counterexample, and the right version is stated in DEPARTURES.md.
- A proof does not count if it uses `sorry`, `native_decide`, an axiom beyond propext, Classical.choice and Quot.sound, a statement that is true by definition, or hypotheses that nothing satisfies.
- Every change of a target after this page (altered, dropped, made stronger) goes to DEPARTURES.md with its reason.

## 4. Checks

`check.py` compiles every file from source with the pinned Lean and Mathlib, lists the axioms of every theorem and fails on anything beyond the three. The sabotage file is compiled the same way. Its statements are false versions of the targets, each with a proof that it is false.

## 5. What a full pass does not mean

It is mathematics. It does not show that nature obeys the even clock, that the rule is true, that the theory is complete, or that a collapse makes such a point. Curved clouds with matter stay numerical (ECS1), except for part C, which takes the slice as given. It closes none of the failures on record. Earlier work on slices of largest volume with singular points (Bartnik and Simon 1982, Ecker 1986) and on the field of a point charge of Born and Infeld is **to be checked** before anything here is called new; nothing here is claimed as new.

Termination line: LCC24; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
