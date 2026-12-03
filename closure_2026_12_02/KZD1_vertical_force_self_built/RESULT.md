# KZD1 RESULT: a self-built vertical Jeans K_z from Gaia DR4 (2026-12-02/03)

**Verdict: NO VERDICT for form B and LEVEL against LCDM's halo predicted in advance, on every row and both footings.**
KZD1 lane labels, self-built, not registered labels of MW11-MW13 (decision 2026-11-25 line 16; 2026-12-02g). Self-built
only; not independent of the theory's author. kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED.
Adopts nothing.

## What was frozen, in order (all pushed before any DR4 row existed)
1. Criteria, committed alone (local 361da677a3, origin e348fa3fb8).
2. Predictions from the record's frozen code (origin 576f9bfeaf; sha256 kzd1_predictions.json 11ff66f7...): CFG553's
   sealed machinery reproduced to 1.3e-7 (K1); LFL1's halo predicted in advance reproduced exactly (K2).
3. Addendum A1 (origin f5bdfb8354): the headline H = K_z(R0, 2.0)/K_z(R0, 1.1), and the plain finding that **no
   vertical statistic can separate form B from LCDM**: form B's bracket contains two round readings (RM-v, RM-phi)
   that sit on LCDM's predicted halo (0.0-0.5 forecast sigma on every shape statistic tried). Only the retired phantom
   disc (PD) separates, at about 1.8-2 forecast sigma.
4. Departures D1-D10 (DEPARTURES.md), each before the data it could touch. Twins: T1 failed as frozen and passed after
   D1/D2 (K_z(R0, 1.1) +0.26 %); T2 (tilted) **fails as frozen** by a hair (median |bias| 3.06 % vs 3 %; both R0 cells
   pass), so D6 scores only the nine cells both twins recover; T3 bites (+52 %).

## DR4 data
48 async jobs to ESA (logged in, D5; one at a time), 825,362 rows, no duplicates, every row with a
tentative_parallax_bias. Tracers: 518,301 luminous red giants in the complete volume, 507,633 with valid single-star RVs.
The query's first form failed on ESA because LOG10 met negative parallaxes (D9; same rows after the fix).

## Numbers (K_z / 2 pi G in Msun/pc^2, model frame; stat = bootstrap; total = stat + every systematic)
| quantity | DR4 | form B bracket (canonical / alt) | LCDM predicted halo |
|---|---|---|---|
| K_z(R0, 1.1) (MW11) | 72.0 +- 1.6 stat +- 14.1 total | RM-v 68.2-79.9 / 69.7-81.4; RM-phi 64.8-75.8 / 66.1-77.2; PD 84.6-95.5 / 89.2-100.3 | 71.2-84.7 |
| K_z(R0, 2.0) | 98.1 +- 2.5 +- 43.1 | RM-v 82.2-96.0 / 84.7-98.7 | 87.3-104.4 |
| Sigma_true(<1.1) (MW13) | 70.3 +- 14.5 | RM-v 68.4-78.8 | 68.4-81.2 |
| Sigma_dark(<1.1), s = 1 | 15.2 +- 14.5 | RM-v 17.9-19.3 | 17.8-21.6 |
| rho_dark slab 1.1-2.0 kpc | 0.45 +- 0.68 GeV/cm^3 | RM-v 0.30-0.32 | 0.30-0.36 |
| headline H | 1.362 +- 0.046 stat +- 0.382 total | RM-v 1.202-1.216; RM-phi 1.172-1.187; PD 1.116-1.123 | 1.221-1.237 |
| MW12 vector, 9 cells | chi2 RM-v 3.0 / 2.9, RM-phi 3.3 / 3.2, PD 16.4 / 20.5 | | 2.5-2.7 |

Labels, both footings: form B kill-only NO VERDICT on every row; like for like LEVEL on every row (vector Delta -0.5
canonical, -0.4 alt); headline H: LEVEL (form B vs LCDM) and LEVEL (disc vs round). History (retired readings vs the
NFW fitted to DR3, no weight): NOT DIAGNOSTIC everywhere. Robustness (two tracers, four R0 values): no label changes.
The Oort limit rho_tot(R0, 0) is not measured (no slice below |z| = 0.2).

## What limits it, plainly
- **The parallax-bias term dominates.** The frozen systematic re-runs with the bias correction x0 and x2; that alone
  moves K_z(R0, 1.1) by 12.4 and H by 0.18. With it, the error is about 9 times the stat error and 7 times the
  forecast (the mock had no parallax bias). Next are the estimator form (D2 vs the frozen local fit; H 0.27) and the
  latitude cut (H 0.16).
- **Information only, no label (stat errors alone):** K_z(R0, 1.1) = 72.0 sits inside RM-v, RM-phi, the predicted
  halo and the DR3-fitted NFW, and 8-11 stat sigma below PD (the retired phantom disc). H = 1.36 sits about 2.8 stat
  sigma above the halo band and 3.2 above RM-v's, i.e. K_z grows with height faster than every model; the parallax-bias
  shift (0.18) and the estimator shift (0.27) are each larger than that gap, so it is not a finding.
- The D6 cells were chosen from the twins; a twin pass on them is by construction.
- The DR3 rehearsal did not run before DR4 (D10: the ARI mirror's queue held the job for over five hours); the full
  code path was rehearsed on a tilted mock. The DR3 fetch was stopped on 2026-12-03 with no row received (D11): there is no DR3 rehearsal.

## Files
FROZEN_CRITERIA.md, ADDENDUM_A1_HEADLINE.md, DEPARTURES.md; kzd1_predict.py/.out, kzd1_predictions.json,
PREDICTIONS_HASH.txt; kzd1_core.py, kzd1_twin.py (+ T1/T2 and T3 outputs), kzd1_fetch.py, kzd1_fetch_login.sh,
kzd1_fetch_rvs.py (unused fallback), kzd1_run.py; kzd1_dr4.out/.json. Raw DR4 rows live outside git
(`_external_data/kzd1_dr4/`, hashes in kzd1_dr4.out).
