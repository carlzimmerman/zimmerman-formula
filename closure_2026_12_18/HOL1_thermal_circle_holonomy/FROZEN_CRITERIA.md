# HOL1 — can a winding or holonomy around the de Sitter thermal circle pick the circumference? (frozen criteria)

Written and committed alone, 2026-12-18, before any script, Lean file, number or output of this lane.
Information only. Adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED unchanged;
footings never pooled.

## Question

AFA1 and NRM1 (closure_2026_12_18) reduce kappa = 1/2 to one statement: the thermal acceleration scale
is set by the **circumference** of the Euclidean thermal circle, c^2/a_T = C = hbar c/(k_B T_dS) = 2 pi c/H
(alpha = 1), not by its **radius** c/H (alpha = 2 pi, Unruh/KMS). **Does any winding, holonomy or
boundary-condition mechanism around that circle produce the circumference with no tuned constant?**

Convention: a scale a = alpha cH/(2 pi); kappa = alpha/2 under the TVP-3 dictionary (KR22).

## Routes (all declared now)

Each route gives the lowest non-zero rate omega* on the circle (a = c omega*) unless stated.

- **W1 unit winding of a 2 pi-periodic phase** (compact boson, phi -> phi + 2 pi): gradient 2 pi/C.
- **W2 first momentum (Kaluza-Klein) mode** on the circle: k = 2 pi/C.
- **W3 Euclidean Rindler regularity**: boost angle a beta/c = 2 pi around the full circle.
- **W4 antiperiodic (fermionic) boundary condition**: lowest Matsubara pi k_B T/hbar.
- **W5 Bohr-Sommerfeld ground state with Maslov index** (action pi hbar instead of 2 pi hbar): a beta/c = pi.
- **W6 Z_N centre holonomy** (Polyakov loop e^{2 pi i/N}, twisted mode omega = 2 pi k_B T/(N hbar)),
  N = 2..12. **A family with a free integer**: reported in full, the nearest N named, but it cannot carry
  the positive word unless a principle fixes N (none is declared).
- **W7 Euclidean de Sitter S^4 invariant lengths** L (a = c^2/L), radius l = c/H: antipodal geodesic
  pi l; volume length (8 pi^2/3)^{1/4} l; first scalar Laplacian gap sqrt(4)/l (a = c^2 sqrt(lambda_1)).
- **W8 "velocity c in one full period"** a = c/beta_t, beta_t = hbar/(k_B T_dS): **declared DEFINITIONAL**
  (it is the circumference rule N8 of NRM1 = TVP-T in time form). Cannot carry the positive word.
- **W9 great-circle length of S^4** (2 pi l, a = c^2/L): equal to C; **declared DEFINITIONAL** for the
  same reason (it is the circumference itself, with no mechanism selecting it).

## Theorem to certify (Lean)

For any finite-order holonomy (twist a rational fraction p/q of a full turn) the lowest twisted rate is
2 pi (p/q) k_B T/hbar, so alpha = 2 pi p/q. **alpha = 1 would need pi = q/(2p), i.e. pi rational.** Lean
(`HOL1.lean`, Mathlib `irrational_pi`): for all integers p, q with q != 0, 2 pi p/q != 1. Also certified:
W1-W3 alpha = 2 pi; W4, W5 alpha = pi; W6 alpha = 2 pi/N != 1 for every positive integer N. A false twin
`HOL1_MUTATE.lean` must fail.

## Verdict words (rule only)

- **HOLONOMY-PICKS-CIRCUMFERENCE** if a non-definitional, non-family route gives |alpha - 1| < 1e-9.
- **HOLONOMY-PICKS-RADIUS** otherwise: the result then states that no finite-order holonomy can give
  alpha = 1 (Lean), names the nearest route and the nearest family member, and says TVP-T stays a postulate.

## Checks (normal must pass all; exit 1 on any failure)

- Z0 W1-W3 alpha = 2 pi to 1e-12 (computed from their formulas).
- Z1 W4, W5 alpha = pi; W6 alpha = 2 pi/N for N = 2..12, none within 1e-9 of 1.
- Z2 W7 lengths computed (S^4 volume 8 pi^2 l^4/3 by sympy integration of the round metric; Laplacian
  gap l(l+3) at l = 1).
- Z3 W8 and W9 give alpha = 1 and carry the DEFINITIONAL flag.
- Z4 rational-holonomy scan: every p/q with 1 <= q <= 1000, 0 < p < q has |2 pi p/q - 1| > 0 (min
  reported; it is a numerical companion to the Lean theorem, not a proof).
- Z5 verdict from the rule only (definitional and family routes excluded).
- Z6 wording: if HOLONOMY-PICKS-RADIUS, the output names the pi-irrationality obstruction and says no gate
  word moves.

## Declared MUTATE (KAPPA_HOL1_MUTATE=1)

W8 relabelled as dynamical. Expected: the word becomes HOLONOMY-PICKS-CIRCUMFERENCE; Z3, Z5, Z6 fail; exit 1.

## Files

`FROZEN_CRITERIA.md` (this, committed alone), `hol1_holonomy.py`, `hol1_holonomy.out`,
`hol1_holonomy_MUTATE.out`, `hol1_results.json`, `hol1_results_MUTATE.json`, `HOL1.lean`,
`HOL1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt`, `HOL1_RESULT.md`.
