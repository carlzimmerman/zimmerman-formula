Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.

# LCC28 frozen criteria: no late even slice under a last light, in Lean

2027-01-01. Written before any Lean file of this lane. Cold dark energy, never a particle. No data are read, no program of another lane is run.

## The question

Six papers of 30 December 2026 ("Vacuum gravitational collapse I to VI") claim that gravity waves alone can collapse to a singular end that far observers see. [ECS2](../ECS2_the_clock_in_the_new_vacuum_collapse/RESULT.md) shows by hand: in such a space-time no even slice (trace of its bending zero, rate 1 far away) exists later than some finite far time T\*. So a clock made of even slices stops.

**Can the analytic heart of that theorem be proved in Lean,** with everything that comes from elsewhere (the positive mass theorem, the far zone as the papers claim it) as named hypotheses?

## The setting

G = c = 1. x in three-space, r = |x|, far zone r > R1 >= 1. Fixed for the space-time: E > 0, C > 0, 0 < delta <= 1/2, a function om(r) >= 0 that goes to 0. A slice is t = f(x) in the far zone, with far time T. f is twice differentiable, the rest once along rays.

| | named hypothesis |
|---|---|
| H1 | f >= 0; f -> T far away; abs(f(x) - f(y)) <= 1.1 abs(x - y) when the straight piece from x to y stays in the far zone |
| H2, mass | v in (0,1], v -> 1; ka >= 0 (size of the bending), nu >= 0 (slope of v); the integral of (8 nu^2 + ka^2 v^2) m over r > R1 is at most 16 pi E; volume factor m >= (1 - om)/ga |
| H3, lean | ga >= 1, ga -> 1; along rays abs(dv/dr) <= (1 + om) nu, and where ga < 2 abs(d ga/dr) <= (1 + om)(sqrt3 ka + 7 N), N >= 0 the unsteadiness of the far frame |
| H4, slope | abs(df/dr) <= 1 + om; where ga < 2 also <= sqrt(1 - 1/ga^2) + om |
| H5, steady frame | a function u with abs(du/dr - (df/dr - 1)) <= om along rays, abs(u - (f - r)) <= (delta/2) r, N <= C r^(-1/2)/(1 + abs u) |
| H6, last light | f(x) <= (1 + om(r)) r |
| H7 | where f > (1 - delta) r, u does not rise outward along a ray |
| H8, evenness where t <= r/2 | Sum A_ij(x,f,grad f) d_i d_j f + B(x,f,grad f) = 0, A positive semidefinite, abs(A - A0) <= C r^(-1/2) with A0(p) = 1 + p p^T/(1 - abs(p)^2) (flat space), abs(B) <= C (t r^(-5/2) + abs(p) r^(-3/2)), for 0 <= t <= r/2, abs(p) <= 1/2 |

## Targets

| | statement | what it will NOT mean |
|---|---|---|
| T1 | q = phi(ga) v, phi(g) = (2 - g)^2 below 2 and 0 from 2 on. Its slope along rays; and the sum over directions of (1 - q)^2 at radius r is at most K (E/r + J^2), J any bound, over all rays, of the integral of N beyond r where ga < 2 | nothing about slices that are not in the far zone |
| T2 | J at the radius rho l goes to 0 as l grows (rho fixed), l such that f < r/2 beyond l; with an explicit bound of the kind l^(-1/2) log l | |
| T3 | (df/dr)^2 <= 4 (1 - q) + 2 om^2; so the means of f over two spheres a < b beyond rho l differ by at most (b - a) ep(l), ep(l) -> 0 | |
| T4 | for large l there is no x0 with abs(x0) about l and f(x0) >= abs(x0)/2 | |
| T5 | the floor: if f < r/2 beyond T, then for large T f lies above an explicit function W that is a fixed part of T at a fixed multiple of T | not that W is the best floor |
| T6 | for given E, C, delta, om, R1 there is a finite T\* such that no slice with H1 to H8 has T >= T\* | not a check of the papers, nor of H1 to H8 for a given space-time |
| T7 | H1 to H8 can be met: flat space, level slice f = T, T <= R1 | |
| T8 | needed: (a) without H6 level slices meet all the rest for every T; (b) without H2, or with E not fixed, there is a slice for every T (flat space, a round slice that leans under the last light). Explicit functions | not that the other six are needed |
| T9, extra | H3 and H4 pointwise from Lorentz algebra and the product rule; or H8 from a metric in coordinates | |
| T10, extra | an explicit T\* | |

No target fails for want of T9 or T10.

## Words

- **PROVED:** the statement above, about objects written out in the file, with no hypothesis that the words do not name. Axioms: propext, Classical.choice, Quot.sound only. No `sorry`, no `native_decide`, no raised limits.
- **REPAIRED:** a statement or a step as given is wrong; the fault is named with a counterexample and the mended statement is proved.
- **WEAKENED:** proved only with one more hypothesis, for fewer slices, or with less in the conclusion. Named as such.
- **REFUTED:** a counterexample and no repair. It counts as much as a proof.
- **NOT PROVED:** anything else. Every change after this page goes to DEPARTURES.md.

## Not blind

The route was given with the question, checked by hand by its author only. Before this page I went through all six steps by hand and found no fault. What I expect to do otherwise than the route, without any change of a statement: Cauchy-Schwarz replaced by 2ab <= a^2 + b^2 where only a mean is needed; patches of directions in place of balls in step 5; in step 6 a simpler floor, W = beta T (1 - sqrt(T/r)) with beta < 1. Its bending in flat space is a fixed part of r^(-5/2), the same power as the first part of B. So the power k of the route may be 1/2.

**Odds of PROVED as stated:** T1 0.96, T2 0.95, T3 0.97, T4 0.96, T5 0.96, T6 0.94, T7 0.97, T8 0.93, T9 0.7, T10 0.75.

## What a full pass does not mean

It is mathematics about functions that meet H1 to H8. It is not a check of the six papers, and not a proof that their space-times have such a far zone. It is ordinary gravity only; the push of the theory is not in it. It does not say what comes after the last even slice. It does not show that the even clock is nature's. It closes none of the failures on record.

LCC28; Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
