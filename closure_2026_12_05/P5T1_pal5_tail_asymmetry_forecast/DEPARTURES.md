# P5T1 departures (2026-12-05; each made after the independent Opus review and before the first full run)

Criteria: `FROZEN_CRITERIA.md` (origin 7a2c010ce6). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
Before the review the only run was a smoke test of K2 and K3 (no saddle, Delta or dA computed). The reviewer read the
criteria, the script and D10's solver and ran its own small tests; it did not compute Delta_B or dA.

- **D1 (review finding 1: a real self-force, removed from the frame).** In the Milky Way's non-uniform field, form B
  gives the cluster's own perturbation psi a nonzero mass-weighted z-gradient F (the reviewer measured about -1.4e-5 a0
  at the canonical floor, grid-converged to about 1.5 %; zero in the Newton limit, about 1e-7 in a uniform field). So
  the cluster's centre-of-mass acceleration is not g_MW(R_GC), and a frame with Omega^2 = g_MW(R_GC) / R_GC leaves a
  linear term F z in Phi_eff that would move Delta by about 3e-3 (about 0.015 in A). The frozen line "Omega^2 =
  g_MW(R_GC) / R_GC" is kept for the Galactic term, and F z is subtracted from form B's cluster potential (F =
  Plummer-mass-weighted mean of d psi / dz over the grid). This is the same as putting the cluster's real centre-of-mass
  acceleration into the frame, which is where its stars orbit. F is printed for every solve.
- **D2 (review finding 2: K5's reference).** The criteria's sentence "Plummer at 2-3 a is within a few per cent of a
  point mass" is wrong (enclosed mass there about 80 %; the Plummer saddle sits 4-5 % inside the point-mass r_J). K5
  now compares the Newton saddles with the Plummer tidal root, y / (1 + r^2)^1.5 = (Omega^2 - dg/dR) a / a0, at 1 %
  (tighter than the frozen 5 %); the third-order sign and ratio test is kept. The point-mass r_J is still printed.
- **D3 (review finding 3: MUTATE was vacuous).** Moving the Galactic centre to the other side gives the exact mirror
  solution, so it cannot catch a sign error in the background; and dA has an even part (the Galactic third-order term
  over form B's deeper well) that does not flip, so "dA flips within 10 %" could fail on correct code. The separate
  MUTATE run is replaced by K7 inside the main run: the mirrored solve must equal the main solve reflected in theta to
  1e-8, and F must flip to 1e-6. The orientation itself is tested by K2 (against D10's own uniform +x_e solver) and K6.
- **D4 (review finding 4: K3 tested the wrong solver and could not fail).** K3 is replaced by a self-force gate:
  RadialSolver with the centre at 1e7 a (uniform field) must give |F| below 5 % of F in the real radial field (canonical,
  E_mid, L* floor), i.e. D1's F comes from the field's gradient, not from the grid.
- **D5 (review finding 5: silent non-convergence).** Every solve must reach a scaled residual below 1e-10; any failure
  is listed and makes the word NOT EVALUABLE.
- **D6 (review finding 7: off-axis cells).** psi on the axis is extrapolated from the two polar cells,
  (9 psi_0 - psi_1) / 8 (and the same at theta = pi), instead of read half a cell off the axis.
- **D7 (review finding 6: no gate on the background vector).** K6: the background's r- and theta-face components equal
  finite differences of the Milky Way potential (tabulated from the same law model) to 1e-4 x_e inside 10 a.
- **Not changed (review findings 8-10, notes).** phi0 at the innermost cell (affects only the mean depth, second order
  after D1); Robin boundary at 200 a (the reviewer found F changes 1.5 % from 100 a to 400 a; K4 covers 100 a); K1 at
  Lam = 1e4 in units of a (correct as written).
