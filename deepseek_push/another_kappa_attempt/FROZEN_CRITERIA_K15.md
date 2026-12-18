# FROZEN CRITERIA — K15: Lean closure of the K11 falsifier ladder and full rival non-hit map

Lane `deepseek_push/another_kappa_attempt`. Written 2026-12-17 before the K15 Lean file,
script, note or committed numbers. K15 adds no physics parameter; it closes a certification gap
left by K11: the p=4, d=4 and d=2 candidate values were sympy-only while the other ladder rivals
already had Lean non-hit theorems.

## Setup

K11's 11-row falsifier ladder has one reference (Gaussian 1/2) and ten rivals. K15 adds a new
Lean library `LadderKappa` (11th library) with exact definitions, squares and non-hit/inequality
theorems for the three missing rows:
$$k_{d4}=\frac{8}{3\sqrt3\,\pi}=0.4900701\ldots,\qquad
k_{p4}=\sqrt{\frac{\sqrt2}{6}}=0.4854918\ldots,\qquad
k_{d2}=\frac{2\sqrt6}{3\pi}=0.5197979\ldots .$$
The remaining seven rivals are already certified: P-ME in
\Lea{AnotherKappaFollowup.laplace_rival_not_half}, full $J_x$ in
\Lea{FullJxKappa.full_jx_kappa_ne_half}, $\kappa_{\rm PT}$/rms-time in
\Lea{DictionaryKappa.kappa_PT_ne_half}, swapped/mode/component in \Lea{ClosureKappa}, and d=1
in \Lea{RobustKappa.kappa_d1_ne_half}.

## Criteria (PASS/FAIL fixed before the formal edits)

| id | criterion | PASS condition |
|---|---|---|
| V0 | `LadderKappa` definitions and squares | `kD4`, `kP4`, `kD2` defined; `d4_sq : kD4^2 = 64/(27π^2)`; `p4_sq : kP4^2 = √2/6`; `d2_sq : kD2^2 = 8/(3π^2)`; build exit 0; axioms clean; no sorry |
| V1 | inequalities and non-hits | `d4_lt_half`, `d4_ne_half`; `p4_lt_half`, `p4_ne_half`; `d2_gt_half`, `d2_ne_half`; proofs use only the Mathlib bounds $3.14<\pi<3.15$ / $\pi<16/5$ and $\sqrt2<3/2$; build exit 0; `LadderKappa` 9 theorems |
| V2 | full 11-row mapping | audit maps all 11 K11 rows (reference Gaussian + ten rivals) to either "reference" or an existing Lean non-hit theorem; no row missing; no false proof names |
| V3 | capture totals | total across 11 libraries = 68 theorems (59 + 9); all captures build successfully; allowed axioms only (subset `[propext, Classical.choice, Quot.sound]`); `sorryAx` 0 |
| V4 | scope | K15 is certification only; no gate word moves; frozen v3s unchanged; no claim that K15 derives any candidate value or changes K11 numbers |
| V5 | verdict | `LADDER-LEAN-CLOSED`: all ten rivals have Lean non-hit theorems; the 3 missing rows are now certified; totals 68 theorems / 11 libraries; no gate word moves |

## Declared mutation

`KAPPA15_MUTATE=1`: replace the d=4 rival mapping with an unregistered theorem name
(`d4_phantom_not_half`) in the mapping audit. Expected: V2 and V5 fail as declared; exits 1.
The Lean files are untouched.

## Scope

Elementary algebra and inequality proofs with Mathlib real/π bounds; no new dynamics; no
changes to K11 values or the frozen record; footings never pooled.
