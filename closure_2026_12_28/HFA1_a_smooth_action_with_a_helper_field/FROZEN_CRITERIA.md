# HFA1, frozen before any run that votes: is there a smooth action whose cold fluid has push and weight differ by s^2/a0?

2026-12-28, on Carl's request. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; every statement here is for every G > 0 and a0 > 0, so for both footings alike, never pooled. No data are read.

## The question

[NCC1](../../closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md) proved: a cold fluid gives v^4 = G M a0 down to the weakest pulls exactly if, at weak field, its push s is s^2/a0 more than its own weight Q(s). It also proved (`odd_push`) that an action smooth in the square of the field cannot do it: the field's action needs a term |field|^3, which the published theories put in by hand. [WPW1](../../closure_2026_12_26/WPW1_why_the_push_matches_the_weight/RESULT.md) found no reason for the match of push and weight.

Asked here: one candidate action, written down in one go, in which no |field|^3 stands. Does the law come out of it, and at what price?

## The candidate (c = 1, signs - + + +)

S = integral of sqrt(-g) [ R/(16 pi G) - e^(-eta) F_mn F^mn/(16 pi G) + a0^2 (sinh eta - eta)/(4 pi G) ] + the fluid + ordinary matter

- F is the field that starts on the cold fluid and on nothing else, as in NCC1. The fluid is dust with one unit of charge for each unit of mass in these units, so the field's strength s is the push on a unit of fluid.
- eta is a helper field. It has no derivative in the action. e^(-eta) says how strongly the fluid makes its field.
- At rest the field's part, in units of 1/(4 pi G), is e^(-eta) s^2/2 + a0^2 (sinh eta - eta).

**What is put in, said before any test:** (1) the fluid's charge, set so that push = weight where eta = 0; (2) the potential sinh eta - eta: odd, so without a term eta^2, and without a slope at 0; (3) its size a0^2; (4) that eta has no derivative term; (5) which of the helper's answers is taken. The candidate is therefore not a reason for the match of push and weight, and a0 is not derived. This page cannot earn the word A REASON.

## What was done before this freeze

By hand, and with a sympy check of ten lines: the helper's equation has the two answers eta = ln(1 + s/a0) and eta = ln(1 - s/a0); the first gives Q = a0 s/(a0 + s), the second Q = a0 s/(a0 - s); the Lagrangian's second slope in eta is +a0 s at the first and -a0 s at the second; the potential is odd and starts with a0^2 eta^3/6. So the expectations below are not blind. Nothing else was run.

## Tests and kill lines

Each test is run in Python ([hfa1.py](hfa1.py)) and, where it is a statement, proved in Lean ([statements](HFA1_Statement.lean), frozen with this page; proofs come after).

| | test | kill line | expected |
|---|---|---|---|
| T1 | **The law.** Solve the helper's equation by root finding, not by formula, for s/a0 from 1e-6 to 1e3; take the weight as the slope of the Lagrangian in s | the weight differs from a0 s/(a0 + s) by more than 1e-8 of itself anywhere: **NOT THE LAW** | passes |
| T2 | **Carried over to Einstein's gravity in full.** The field's energy and stress from the action with the helper, against NCC1's `field` for Q = a0 s/(a0 + s) (energy s Q - L, the same pulled along the field, L pressed across), by computer algebra for a round body at rest | any of the four differs: **NOT CARRIED OVER**; then NCC1's exact galaxies (G8, `law_is_met`) are not known to solve this action | passes |
| T3 | **The mirror answer, at rest.** With eta = ln(1 - s/a0), in everyday gravity: what must ordinary matter pull with, g - Q(g)? | positive for some 0 < g < a0: **TWO ANSWERS AT REST** | negative for all: ordinary matter would have to push, so only the law's answer can rest round it |
| T4 | **Energy.** At a given own pull D of the fluid (which is what Gauss's law gives), the field's energy e^eta D^2/2 - a0^2 (sinh eta - eta) as it depends on eta | the law's answer is not where it is least: **NOT HELD BY ENERGY**, the helper must be forbidden to give way | not held: the law's answer is where it is greatest, the mirror answer where it is least, and beyond the law's answer it falls without end |
| T5 | **Ripples.** Speed^2 of ripples across the field, Q/(s Q') (NCC1, by hand) | above 1 on the law's answer: **OUTRUNS LIGHT** without a clock, as every smooth Q that gives the law does | 1 + s/a0 on the law's answer, 1 - s/a0 on the mirror |
| T6 | **Does the match still go in?** Let the fluid's charge be off: weight k times as large, k not 1 | for no k other than 1 is NCC1's `Equal` met, whatever the acceleration: **THE MATCH STILL GOES IN** | so |
| T7 | **A derivative term for the helper.** Size of an ordinary one, (grad eta)^2/(8 pi G), against the potential, for a0 = 1.2e-10 m/s^2 at 10 kpc, in SI | above 1: such a term would hold eta fixed across a galaxy, so it must be absent or tiny: **NO ORDINARY DERIVATIVE TERM** | about 1e12 |

Known answers, run first; if one fails the lane is NOT EVALUABLE: (i) with the potential taken away and eta = 0 the weight is s (Maxwell's field: push = weight, no law); (ii) the root finder returns ln 2 at s = a0 to 1e-12; (iii) the stress of Maxwell's field comes out as s^2/2 times (energy, pull along, press across, press across).

Sabotage, in files of its own: the potential a0^2 (sinh eta - 0.99 eta), a slope left in. T1 must then fail by more than 1e-3 at s = a0.

## The word

- **FOUND:** T1 and T2 pass, T3 leaves one answer at rest, T4 holds by energy, T5 does not outrun light, and nothing in the list of what is put in is needed. Cannot be reached: (1) to (5) are put in, see above.
- **THE LAW FROM A SMOOTH ACTION, AT A PRICE:** T1 and T2 pass; the price is every line of T3 to T7 that falls, named one by one, and the five things put in.
- **NOT FOUND:** T1 or T2 fails.

Whatever the word: no evidence that nature has such a helper; the three failures on record (satellites, the Milky Way, galaxies in clusters) are not touched; that a fluid which pushes at least as hard as it weighs does not gather by itself (WPW1) holds here too; the universe as a whole, and the fluid in motion, are not treated.

## Lean

`HFA1_Statement.lean` holds the statements H1 to H10 and two altered statements A1, A2 that are to be proved false. Its `Equal` is NCC1's, word for word, and its `Qlaw` is the function of NCC1's G8 and `law_is_met`, so those theorems speak of this action's fluid once T2 holds. Nothing of NCC1 is proved again.
