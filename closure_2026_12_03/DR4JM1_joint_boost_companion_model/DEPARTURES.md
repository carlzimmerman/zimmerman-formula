# DR4JM1 departures (append-only)

## D1 (2026-12-03, about 04:25 UTC): grid extended and refined, by the frozen edge rule and grid check

What triggered it: the first complete model grid (THAT canonical, frozen grid) was fitted to the data. Its v_c posterior sat
entirely in the top grid step (edge fraction 1.0 at v_c = 0.60 km/s), which the frozen edge rule (section 3) says must be met
by extending the grid in a departure; and the frozen grid check failed (doubling the spacing moved A by 0.80 sigma_A, mark
0.2). **Disclosure: that first fit's numbers were seen** (THAT canonical: A = +0.27 +0.16/-0.12, k = 1.037, alpha = 1.33,
f = 0.03 / 0.04 / 0.13, v_c at the edge). They are archived under the ignored `out_v0/` and are not used.

Change (nothing else changes: model, likelihood, words, twins and pass marks stay as frozen):
- v_c grid: {0.04, 0.06, 0.09, 0.13, 0.19, 0.28, 0.40, 0.60} -> add {0.85, 1.2, 1.7, 2.4} km/s (12 values, log-uniform prior).
- k grid: 0.98-1.10 step 0.01 -> 0.99-1.08 step 0.005 (19 values; the first fit's k posterior was 1.027-1.043, sigma 0.008).
- alpha grid: 0.8-2.0 step 0.15 -> 1.0-1.9 step 0.075 (13 values; it still contains twin (e)'s planted 1.8).
- A and f grids unchanged. The grid check is unchanged in form (every second point in k, A, alpha, f).
- The information rows' histograms (registered catalogue; theta >= 4 arcsec) are built in a separate grid job (memory).
All other grids were stopped and are rebuilt on the new grid; the library draws (seeds) are unchanged.

## D2 (2026-12-03, about 05:15 UTC): finer A grid for templates whose frozen grid check fails

On the D1 grid the frozen grid check passed for THAT canonical (A moved -0.09 sigma when the spacing was doubled) but failed for
TP6 (canonical -0.76 sigma, alt -0.70 sigma; mark 0.2). Halving one axis at a time (TP6 canonical) moved A by +0.09 (k),
+0.26 (A), 0.00 (alpha) and -0.11 (f) sigma: the A spacing (0.2, about one sigma_A) is the main cause. **Disclosure: the D1
TP6 numbers were seen** (A = +0.54 canonical / +0.43 alt, about 2.6-2.7 sigma above 0; they are superseded, not used).

Change: for every template whose check fails, midpoint A nodes (-0.5, -0.3, ..., 1.9) are added and that template's A grid
becomes [-0.6, 2.0] at step 0.1 (flat prior over this range; the edge rule still applies). The grid check is then the frozen
one on this grid (every second point: back to step 0.2). Applied first to TP6 (both footings); BL and G018t get the same
treatment if their check fails. Information rows (registered catalogue, theta >= 4 arcsec) stay on the D1 A grid.

## D3 (2026-12-03, about 05:20 UTC): calibration and power skies fitted on a window of the grid (compute)

A full-grid fit takes about 20 s and 2.5 GB; the frozen calibration (3 x 50 skies per template-footing) and power (3 x 100 per
footing) need about 1,650 fits. Library count skies are therefore fitted on a window of the grid: alpha within +-4 nodes
(+-0.3) and v_c within +-2 nodes of the data's A-free node; k, A and f keep their full grids. Each sky fit records the
posterior mass at the window's alpha / v_c edges (win_edge), and the report counts skies with win_edge > 0.05. The data fits,
the twins and the second path use the full grid. No number of a calibration or power sky had been computed before this change
(the first unwindowed run was stopped after 3 skies and deleted).
D2 applied (05:50-06:20 UTC): the D1-grid check also failed for THAT alt (-0.36 sigma), BL alt (-0.30) and G018t (-1.22); BL
canonical passed (+0.11) and THAT canonical passed (-0.09). Midpoint A nodes are built for THAT alt, BL alt and G018t as for
TP6. **Disclosure: the D1-grid data numbers of all seven template-footings were seen before this** (fits.log).

## D4 (2026-12-03, about 08:00 UTC): finer f grid for the data fits

With D2 the TP6 alt check still failed (-1.36 sigma). Halving one axis at a time moved A by +0.15 (k), -0.05 (A), 0.00
(alpha) and +0.39 (f) sigma; the doubled-spacing fit had jumped to a spurious mode at k = 1.010 (cubic-spline ringing on the
coarse grid). The companion fraction enters the model linearly, so its grid costs no library: f is refined from step 0.025
to 0.0125 (0-0.70) for the data fits, the twins and the second path. With it the frozen check (every second point in k, A,
alpha and f) moves A by +0.13 sigma (TP6 alt) and +0.11 sigma (TP6 canonical): pass. **Disclosure: the TP6 numbers on the
D2 grid were seen** (A = +0.54 canonical, +0.43 alt). Library-sky calibration (LR, deviance, summary statistics) and the power
skies keep f step 0.025 (their fits were already running or done; their role is the distribution of a statistic, not the
headline A); the calibration nodes of THAT canonical, BL canonical and TP6 (both) came from the D2-grid data fits.

## D5 (2026-12-03, about 10:15 UTC): more Monte Carlo samples in the second path

The second path's first run (24,000 uniform samples in the box) had an effective sample size of 89 and read A = +0.43
(-0.41 sigma from the main path; FAIL at the 0.2 mark). With ESS 89 the Monte Carlo error of its median is itself about
0.1-0.2 sigma_A, so the run is repeated with 600,000 samples (same box, same seed rule, same code otherwise). Both runs are
reported; the pass mark is applied to the larger run.
