# ESM1 departures (dated; the frozen criteria file is not edited)

## D1 (PRE-RESULT, 2026-12-07, committed alone before any SPARC solve or graded number): KE2 is read on the ladder grid

**What happened.** KE2 as frozen (smoothing operator, Plummer manufactured solution, 160x48, max rel <= 2e-3) reads
**2.27e-3: FAILS as frozen.** By the frozen rule a failed KE2 is GRADER FAILED for every word.

**Diagnosis (`esm1_ke2_diag.py`, `.out`, `.json`).** The whole miss is the gradient estimator's floor, not the
smoother. The same check with no smoothing at all (the exact Plummer potential put through `aqual.radial_g` at
l = 0) gives the same 2.27e-3, at r = 10 kpc, where the 160x48 log grid on 0.01-3000 kpc is coarse:

| grid | KE2 as frozen | estimator floor (l = 0) | smoother's added error |
|---|---|---|---|
| 160x48 | 2.27e-3 | 2.27e-3 | 1.75e-3 |
| 240x72 | 6.36e-4 | 7.74e-4 | 7.78e-4 |
| 320x96 | 7.54e-4 | 7.54e-4 | 4.37e-4 |

The check I wrote measures the read-out, not the screened-Poisson solve. QMD1's KQ2 (6.2e-4 against 1e-3) used the
same estimator but a different statistic (a ratio of two fields on the same grid), so its floor partly cancelled.

**Departure.** KE2 is read on QX8's ladder grid (240x72), with the frozen line unchanged (2e-3): 6.36e-4, PASSES.
Beside it, on 160x48, the smoother's added error (|err_l - err_0|, max over r, theta rows and l) must also be
<= 2e-3: 1.75e-3, passes. The frozen 160x48 reading (2.27e-3, FAILS) is printed beside every word, and every word
that depends on KE2 carries the tag "(via D1)". Nothing else changes: no line, l, subset, gate or statistic.

**Why it is not tuning.** No SPARC galaxy has been solved and no G10a, G10b or kill-row number exists when this is
committed. The galaxy solves use 160x48 exactly as frozen; KE5 (ladder 240x72 vs 160x48 on the 12-galaxy subset,
<= 0.005 dex in T) is the control that guards their grid error, and it is unchanged.
