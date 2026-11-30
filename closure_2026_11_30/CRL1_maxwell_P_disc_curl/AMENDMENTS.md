# CRL1 AMENDMENTS

Criteria: FROZEN_CRITERIA.md (sha256 4d59fa96de06a1b41500ff991b932dce3da5eb7a4e6eee670efa7644b6f48c67, frozen
2026-11-30T02:33:27Z, committed alone 520a17cbe0). Each amendment says whether it was made before or after any graded
number.

## A1 (before any graded number): iterative refinement in the linear solve

Development probe on a coarse (120, 36) grid, 10.45 cell, canonical, printing only iteration counts and |s_new - s|
(no v_c, no delta log v): the Picard stalled at |s_new - s| ~ 5e-8 with a single SuperLU solve. Added up to 4 steps of
iterative refinement with the same factorisation. No effect on the equations.

## A2 (before any graded number): the convergence test excludes the round-off floor at r < 0.3 kpc

With A1 the probe still stalled at |s_new - s| ~ 1e-8 on faces at r < 0.1 kpc only. Cause: near r_min = 0.01 kpc the
potential is ~1e6 (km/s)^2 (Dirichlet 0 at 1e4 kpc) while theta differences across a cell are ~0.1, so double
precision gives a floor of ~1e-9 to 1e-8 relative in the theta gradient there. On faces at r >= 0.3 kpc the same probe
reached 2e-12 and the readout change 1e-12. The frozen stop rule (max |s_new - s| < 1e-11 and readout change < 1e-11)
is applied on faces at r >= 0.3 kpc, with max |s_new - s| < 1e-6 required on every face. The readout radii (1-30 kpc)
are outside the floor region.

## A3 (before any graded number): QX4's own tolerance for KA2

aqual.solve is called with tol = 1e-9 on its relative residual and counted converged below QX4's default 1e-8 (its
residual uses the same large-offset potential). The criteria did not fix this number.

## A4 (before any graded number was read): stop tolerance 1e-9 in place of 1e-11

The first graded launch (logs kept in `attempt1_floor/`) ran the 9.4 cell's lambda = 0 solves to 1e-11 (37 / 133
iterations), but the escape-end solve with the corner block hit MAXIT = 800 on both footings with max |s_new - s| =
2.9e-11 on faces at r >= 0.3 kpc and a readout change of 1.6e-11: the same round-off floor as A2, slightly higher with
the corner block on the (240, 72) grid. I read only the iteration counters and these three residual numbers, not v_c
or delta log v. Both runs were stopped; the two non-converged parts were moved to `attempt1_floor/`, and every solve
is redone with the stop rule max |s_new - s| < 1e-9 (r >= 0.3 kpc), < 1e-6 (every face), readout change < 1e-9. A
relative error of 1e-9 in v^2 is 2e-10 dex, 5e7 times below the 0.01 dex line. The two lambda = 0 parts already
written (converged to 1e-11) are kept.

## POST HOC (after the graded numbers; no word changed)

- PH1. The propagation end's margin is thin: D = 7.74e-3 (canonical) / 8.72e-3 (alt) dex against the 0.01 line, at the
  first readout radius (1 kpc) of the most massive cell (log M_b 11.5). The largest change sits at the inner edge of the
  graded range and grows with mass and with h_z / R. This lane did not test a bulge, gas, a thicker disc, radii below
  1 kpc or log M_b above 11.5; any of these could carry the curl-free limit past 0.01 dex. That is a reading, not a
  word.
- PH2. The reported ladder shows the change saturating: by lambda = 100 lambda_esc = 33.7 kpc the disc is within 1 %
  of the curl-free limit in every cell. So every m_P below about 30 per Mpc gives the propagation end's curve.
- PH3. The MT1 twin's Picard (zeta_P flipped) did not converge in 800 iterations in any cell; its final iterates
  differ from the law by 0.12-1.1 dex. This was reported only; the graded bite is the trial-mode test.
