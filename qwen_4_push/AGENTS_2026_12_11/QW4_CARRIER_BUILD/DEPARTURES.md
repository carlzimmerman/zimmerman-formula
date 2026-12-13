# QW4_CARRIER_BUILD · DEPARTURES

Every departure from the frozen text, with the reason and the measured consequence. No frozen threshold and no
frozen failure rule was weakened; the two machinery repairs (D3, D4) were made before any number of this lane was
reported and are controlled by `scripts/qw4_machinery_check.py` / `QW4_MACHINERY_CHECK.out`.

## D1 · Twin ansatz (already recorded by the previous session before any number; restated here)

FROZEN_CRITERIA's positive control reads: `psi = rho0/(4 pi lam) + A sin(ku)/(ku)`, `rho = rho0 - lam psi =
-lam A sin(ku)/(ku)`, with `lambda = 1, rho0 = 1, A = -0.3, U = 0.8`.
That literal pair is **not** a solution of the coupled held system: with `psi = rho0/(4 pi lam) + A j0(ku)`,
`grad^2 psi = -A k^2 j0 = -4 pi lam A j0`, while `4 pi rho = 4 pi(rho0 - rho0/(4 pi) - lam A j0)`, so the two agree
only if `rho0 = 0`, contradicting `rho0 = 1`. The exact regular family of
`rho'' + (2/u)rho' + 4 pi lam rho = 0` is `rho = alpha j0(ku)`, `k^2 = 4 pi lam`, and the affine offset `rho0` is
**fixed by the gauge** `phi(U) = 0` to `rho0 = alpha j0(kU)` (not a free `1`). Consequence measured here:
rho0_exact = 0.031833921918 for the frozen numbers, and the fit recovers it to 2e-12 relative.
The lane therefore uses the frozen **numbers** (lambda = 1, A = -0.3, U = 0.8, k = sqrt(4 pi)) with the exact
family `rho = 0.3 j0(ku)`, and lets the least-squares fit return rho0. Threshold unchanged: twin residual `<= 1e-9`;
measured 2.4859e-12 (section 8 of REPORT.md).

## D2 · Compensation layout on the dense grid (interpretation of the frozen formula)

FROZEN_CRITERIA writes `T_fit(u) = 1 + M3(node,u) + w_bin_sum*X`, with `w_bin_sum` "from the compensated table row
(sums 1, 1, 1, 0.8)". Read literally with a u-independent addend, `C_fit(0+) = w_bin_sum*X` exactly, i.e. the fit's
compensation is a **central point mass**, and K5's regular-core test fails in 30/30 cells at 59.486124
(canonical) / 59.502850 (alt), 47.588899 / 47.602280 for the 0.8-sum row. That reading is reported in full as S1
(REPORT section 9); under it the word is REJECTED at **K5**.

The primary run uses the record's own layout, which reproduces the frozen node formula at 0.8x and x exactly:
`astra_63_push/ONE_SHOT.md` line 25 — "increments in tenths of X M_b, distributed uniformly in volume between
adjacent radii 0.12, 0.20, 0.30, 0.42, 0.60, 0.80 times turnaround. Totals are 1, 1, 1 and 0.8" — i.e. five shells
over the six `shell_edges`, matching `Supply.lean`'s five integer-twentieths increments
(`[[0,0,0,10,10],[4,4,4,0,8],[1,1,7,4,7],[0,2,2,4,8]]`, sums [20,20,20,16] = [1,1,1,0.8] X) and `certify.py static`'s
comment "All five added shells have ended by 0.8. The debit starts at 1." The frozen criteria's own feature-radii
requirement (grid nodes at 0.12/0.20/0.30/0.42/0.60/0.80 x_ta) only has content under this layout.
Both readings yield **REJECTED**; the killer differs (K7 primary, K5 literal). No threshold or failure rule changed.

## D3 · `held_test` Poisson antiderivative: two defects repaired before any number was reported

The routine integrates `Y/v^2` exactly per cell with `C(v) = c_i + (4 pi rho_i/3)(v^3 - a_i^3)`, so
`F(v) = -c_i/v + (2 pi rho_i/3)v^2 + (4 pi rho_i/3) a_i^3 / v`. As delivered the script had

1. `c3 = (4 pi rho_i/3) * C_i^3` — the **enclosed mass** cubed where the **left-edge radius** cubed `a_i^3` belongs;
2. `Fmids[i] = F(mid)` — the antiderivative value at the midpoint instead of the increment `F(mid) - F(a_i)`.

Both corrupt phi (the first changes the integrand, the second adds a spurious `F(a_i)` that dominates away from the
origin); with either one the exact held solution is not recovered: lambda* = 0.565 / 1.045 against 1.0 and
normalised residuals 1.492e-02 / 2.143e-01 (`QW4_MACHINERY_CHECK.out`, mutants M4/M5 — both CAUGHT).
The repaired routine reproduces an exactly integrable field to 2.220e-16, an independent per-cell Simpson
quadrature of a cubic-in-v^3 field to 5.329e-14 (threshold 1e-12), and the exact held family with
lambda* = 1.0 (rel 4.9e-11) and a du^2 residual ratio of 4.098. No threshold changed.

## D4 · Twin inner node carries its exact enclosed mass

Starting the twin's cumulative at `C(u0) = 0` drops the interior mass `4 pi int_0^{u0} v^2 rho dv`. At u0 = 1e-3
that is 4.19e-9 (for alpha = 1, k = 0.5) / 1.26e-9 (for alpha = 0.3, k = sqrt(4 pi)), and it leaves a
resolution-independent residual floor of 1.06e-7 / 1.57e-7 — above the frozen 1e-9 twin threshold, i.e. a setup
artifact, not a machinery failure.
The twin now initialises `C(u0)` with its exact analytic value (a legitimate operation for an analytic control;
the K7 repairs are untouched and start from their own `C_rep(first node) <= 2.22e-16`). Frozen threshold 1e-9 kept;
measured 2.4859e-12.

## D5 · K7 grid-convergence guard fails on all 30 cells (reported, not tuned)

The frozen guard requires the normalised residual to move by `<= 1e-6` between 4001 and 8001 nodes. Measured
0/30 pass, drift 3.22e-03 on the representative cell (worst 4.309e-03, best 3.83e-06). Cause: the running-maximum
repair is **discontinuous**, so its held residual is not a convergent quantity. The guard is reported as a second,
independent K7 failure; no threshold was relaxed and the word does not depend on it (the representative cell is
INCOMPATIBLE by the primary residual test).

## D6 · No extended-source baryon profile at these nodes (missing input, named by the frozen criteria)

CLOSURE step 1 says "use the actual baryon profile for extended sources". No committed baryon profile exists at
these nodes, so this lane uses only the point-baryon split hypothesis set of the six stored records. The
extended-source clause is **NOT EVALUATED** and is named as an open step.

## D7 · K4's extension cells include 9 that are outside the Supply.lean box

9 of the 24 extension cells have `x_ta < 112` (canonical bin 2, x = 103.841; all six bin-3 cells at
94.341 / 103.721). They lie outside the hypothesis set of `Astra63.all_inner_amplitudes`; K4's frozen rule fails
only if a cell cannot be evaluated, so they are reported as descriptive rows with their box truth values printed
(`K4.cells[*].box`).

## D8 · The record's donor debit is excluded (frozen hypothesis set, restated)

`certify.py static` states "The debit starts at 1". The debit (the same amount uniformly in the shell 1–3.5 x_ta)
lies outside the carrier and is excluded, as frozen. If included it would add a negative-density shell in
[1, 3.5] x_ta and only strengthen the rejection — consistent with FDP1 A2's finding that the record's rule-6
layout has a negative carrier over 84–98 % of radii.

## D9 · `rho` in the profile tables is the cell-constant density, not a point value

Between knots the frozen construction takes rho uniform per cell. The tables in REPORT section 5 print the density
of the cell **ending** at the tabulated u (`rho_cell_inside`); the K5 scan itself is over all 4007 cells, so a
zero printed at a feature radius means the cell below that radius carries no mass, not that the field is zero
everywhere between knots.

## D10 · No Lean certificate, no network, runtime

No algebraic claim in this lane warrants a Lean file beyond what `astra_63_push/Supply.lean` and
`closure_2026_12_10/FDP1_field_depletion_cost/A2/FDP1A2.lean` already certify; none was written (frozen OUT list).
No network was used. Run: 0.90 s wall, 63.78 MB peak resident memory, numpy 1.26.4, Python 3.14.9.
Scratch (`_scratch/`) is not committed.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
