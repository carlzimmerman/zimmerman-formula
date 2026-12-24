# LCC2 frozen criteria: does the slow action really follow from the relativistic one?

2026-12-24, on Carl's request to go on from [LCC1](../LCC1_calm_charge_in_lean/RESULT.md). Committed alone with [LCC2_Statement.lean](LCC2_Statement.lean), before any proof. **Information only: adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 are FITTED; the statements hold for every G > 0 and a0 > 0, so for both footings alike, never pooled. Cold dark energy, never a particle. No data are read.

## 1. The question

LCC1 proved the law, the push and the meetings, but it started from the slow action of matter at rest. The step before it, from [RFM3's relativistic action](../../closure_2026_12_23/RFM3_relativistic_form_with_a_carried_state/FROZEN_CRITERIA.md) to that slow one, was computer algebra, done for round bodies in a chosen form of the metric. Can it be proved, for any shape and with no form of the metric assumed?

## 2. The targets, in words

s = 1/c^2. The metric is flat space-time plus s h(x), h free in all ten parts.

| | statement |
|---|---|
| U1 | Hilbert's action sqrt(-g) R, with the curvature built from its definition, is Einstein's form with first slopes only plus a divergence, for every metric |
| U2 | theta is the divergence of the clock's direction; the slopes used for fields at rest are those of the four-dimensional metric |
| U3 | with momentum and factor varied away, a stream's part is -M sqrt(-g(V,V)); its momentum is M times its four-velocity, and it can only move slower than light |
| U4 | **the slow limit:** for any two sets of fields at rest that agree outside a ball, the change of the relativistic action times c^4 tends to the change of the slow action. In it: gravity, the clock's lam, Lambda, the push and its energy, nu, kap, warmth, ordinary matter, calm charge and its place |
| U5 | **no form of the metric is assumed:** to bend all four directions alike changes the slow action exactly as a change of Phi = -h_00/2 changes LCC1's, whatever the rest of the metric is; so where the slow action is stationary, LCC1's is |
| U6 | and back: LCC1's fields solve the slow equations of the whole metric, with one potential for matter and light |
| U7 | so the law of galaxies, any shape, eps included, follows from the slow limit of the relativistic action |
| U8 | a moving bit: the same limit, and its path is X'' = -grad Phi - f grad y |

## 3. What counts

- **PROVED:** U1 to U8 as frozen, no `sorry`, only Lean's three standard axioms, everything (LCC1 too) compiled again from source at the end.
- **PART PROVED,** with the names of those that are missing. A statement found false is said to be false and is not quietly changed; a corrected one stands beside it under a new name.
- **Altered statements, each to be proved false in Lean:** (F1) U1 without the divergence; (F2) U6 with only the clock's rate bent and space left flat; (F3) a stream may move at any speed; (F4) free charge feels the push; (F5) U5 (a) with Lambda left out.

## 4. Done before this page was committed

[lcc2_known.py](lcc2_known.py) copies the definitions line by line and holds them against known answers: de Sitter, Schwarzschild, a round 3-sphere, a metric with all ten parts free, and the slow limit in numbers. 7 of 7; with the sign of gravity's action turned 4 of 7 fail. It showed the statements to be likely true. It proves nothing.

## 5. What no word here says

- Not that the theory is right, and nothing about kappa, 5.41, the threshold, eps, K, q or 900 km/s.
- **It is a limit of the action, not of its solutions.** That exact relativistic solutions lie near the slow ones is not claimed. RFM3 has the sizes: below 4e-5.
- **Fields at rest** in U4 to U7; U8 lets one bit move in fields at rest. Waves, the expanding universe and fields that change in time stay RFM3's computer algebra.
- **nu and kap are given numbers here.** For an isolated body both are taken as zero in U5 to U7 (kap drops out by itself). On a closed slice LCC1's T7 has nu. How the means over a slice fix them is not treated.
- **The clock's time is used as time.** That costs nothing, because the action does not depend on coordinates; that sentence is not proved here.
- Lambda is in U4 and U5 (a). The law, U7, is for an isolated body without it; at 100 kpc its pull is about 1e-4 a0.
- Ordinary matter is dust held at its place. What holds it is not modelled.

Expected, written now: U1 0.85, U2 0.85, U3 0.95, U4 0.8, U5 to U7 0.9, U8 0.85.

Termination line: LCC2; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
