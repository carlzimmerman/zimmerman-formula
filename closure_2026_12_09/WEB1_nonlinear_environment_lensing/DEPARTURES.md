# WEB1 departures from FROZEN_CRITERIA.md

Each written before any mock, delta, grade or word of this lane. Numbers quoted here are controls and timings only.

## D1 (Reading 1 estimator)

The bin's excess counts inside R_set are a fraction of a galaxy per lens, so Poisson mocks are mostly empty and the mean
over 12 of them is noise. Reading 1 uses the per-body expectation instead: for each neighbour mass bin j with non-zero
counts n_j inside R_set, delta M_j is the joint-minus-linear flux mass averaged over 12 random positions uniform in the
R_set ball (4 at e 0); delta M = sum_j n_j delta M_j (signed). This is the Poisson mean to first order in the
occupancy (two neighbours inside R_set at once are second order). Lens mass: the bin's CENTRAL median (one mass per bin).

## D2 (Reading 2 box)

K1 on the frozen L 12 Mpc / N 256 grid FAILS with the external field on: max |grid / analytic - 1| = 0.0477 over
0.3-2.7 Mpc (line 0.03) on both footings; it passes at e 0 (0.0242). A diagnostic (not a lane number) shows the cause is
the periodic images: at L 24 the same check reads 0.006 (N 512) at 2.7 Mpc. **Primary Reading 2 grid: L 24 Mpc, N 512
(h 46.9 kpc, the frozen cell size), sigma 70.3 kpc.** The L 12 result is kept in `run_controls.txt` and reported.
Convergence runs scale with it: N 384 at L 24 (h 62.5 kpc), and L 32 / N 576 (h 55.6 kpc). Same line (0.02 dex).

## D3 (linear reference)

K2's G11a mock read 1.9e-8 against the 1e-8 line on the first run because the translated lone templates were stored as
complex64 (storage precision, not physics; the cluster mock, solved without templates, read 1.7e-15). At N 512 a
complex128 template is 1.1 GB, so the linear reference is now each body's lone QUMOND field solved at its own position
(and the lens's at the origin), on the same grid and field. K2 is re-run on this route.

## D4 (mock count)

A 512^3 QUMOND pass takes 10-17 s here, so K = 12 everywhere exceeds 8 h of wall time. By section 3's frozen fallback,
**K = 6 everywhere** (Reading 2 main, convergence, MUTATE). Reading 1 keeps 12 positions (D1; it is cheap).

## D5 (G13a K2 mock)

The cluster mock is solved with lone solves per body (already so in the first run). Unchanged.
