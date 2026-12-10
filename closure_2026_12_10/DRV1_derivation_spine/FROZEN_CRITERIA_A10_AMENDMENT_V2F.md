# DRV1 A10 amendment V2F: the variational functional with boundary-layer faces (frozen before its run)

Carl's decision (2026-12-10). Information only.

As frozen (FROZEN_CRITERIA_A10.md section 1), V2 and V3 PASSED and V4 FAILED (`drv1_a10_checks_v4_frozen.out`):
K0a 1.52e-2 (Newton not converged in 60 steps), K0b 1.22e-1, K0c 1.18e-4. V4 stays FAIL as frozen; no graded row was
run with the frozen functional. Reading (stated before the new run): the half-weight tiling w_f = A_f d_f / 2 covers
the volume twice only if every layer is covered by a face of each family; the frozen functional has no face at the
symmetric plane z = 0 (layer 0 < z < z_c0), at the axis R = 0 (layer 0 < R < R_c0; zero area in cylindrical geometry)
or on Neumann sides, so F(|grad phi|^2) is under-counted there (in K0b's three columns, by a third).

**Functional V2F.** As frozen, plus one face per boundary cell on each zero-flux boundary, with normal component 0
and the transverse component of `cell_grad` at that cell: z = 0 plane (t = gR[i, 0], w = Azf[i, 0] z_c0 / 2), R = 0
axis (t = gz[0, j], w = ARf[0, j] R_c0 / 2), Neumann outer sides (t = gz[-1, j] or gR[i, -1], w = A_f d_f / 2). These
faces add only transverse rows: still A8's `latE fB` with d = 2, Poinc unchanged (normal rows as before).
**Solver change (not the functional).** maxit 100; when the Armijo test is below E's rounding (|dE| <= 1e-14 |E|),
accept the step only if it lowers |grad E|_2, else halve it.
**Checks.** V2, V3, V4 rerun unchanged with V2F (same lines). Then the graded-row rerun and grading exactly as
FROZEN_CRITERIA_A10.md section 1. The V4 FAIL of the frozen functional is recorded beside the result in DEPARTURES.
