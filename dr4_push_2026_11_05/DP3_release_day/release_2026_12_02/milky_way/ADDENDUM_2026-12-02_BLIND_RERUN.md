# Addendum to RESULT_MILKY_WAY_2026-12-02.md: blind re-run and corrections (no label changes)

A blind re-run by a second session's agent reproduced every compared file byte for byte (curve, measurement files, both
scorers, both variants, the post hoc diagnostic) and K4 (0.03354 / 0.03513): `closure_2026_12_02/DR4MWV1_milky_way_blind_rerun/BLIND_RERUN.md`
(origin 5eea0e6083). One stated leak: the agent saw this result's commit subject, so its 34.5 kpc cut is not independent.
These lines correct or add to the RESULT; none changes a label. kappa = 1/2 FITTED; footings never pooled.

1. **Correction: the defect is larger than "about 1 km/s".** With the scale-length fit below 34.5 kpc the curve rises by
   0.88 to 2.35 km/s in 38 of the 39 scored bins and by 4.80 km/s at 22.71 kpc (12 stars).
2. Why the bin appeared: DR3 had 4 stars beyond 34.5 kpc (too few for a bin); with DR4 proper motions two enter and one
   leaves. One entering star (Gaia DR3 3426477801549061504) passes the |v_z| < 100 km/s cut by 0.025 km/s.
3. The frozen error bars are a mixture: in 86 of the 100 bootstrap resamples the scale length is infinite, in 14 finite
   (26 to 574 kpc).
4. The numbers behind NOT DIAGNOSTIC: slope 15-27.5 kpc = -0.3089 +- 0.0722 against form B's band -0.1573..-0.1374
   (canonical, 2.10 sigma away) and -0.1454..-0.1264 (alt, 2.26 sigma), and the fitted NFW's band -0.1823..-0.1629
   (1.75 sigma); slope 15-22 kpc = -0.3062 +- 0.0762. An exclusion needs 3 sigma. Vector chi2 over 39 points: form B
   7.72 / 7.01, fitted NFW 6.06. The curve falls more steeply than all three rivals, none excluded.
5. **Correction: naming and parameters.** The LFL1 rival is "the halo predicted in advance", not "LambdaCDM". Form B has
   no parameter fitted to any rotation curve (its baryon scale is minimised inside the sealed band); the halo predicted
   in advance has none fitted to a curve but takes the best of four preset masses; the sealed rival NFW has two (M200,
   c) fitted to Ou+24's DR3 curve.
6. **Correction: the like-for-like ESA figure.** ESA's 1.24 % is "no probable match"; the like quantity for our 0.01 %
   "no counterpart" is ESA's 0.12 % of DR3 sources with no row. By ESA's probable-match test 66 of our rows (0.05 %)
   fall outside (23 beyond 60 mas, 6 beyond 1 arcsec, max 1,888 mas; 49 with |dG| > 0.5; `mag_diff` holds |dG| only).
   K4's tails: 612 rows differ from DR3 by more than 1 mas/yr, 43 by more than 5.
7. The P2 labels are SB1's alone while the window stays open to 2027-12-31; **every LFL1 cell carries "self-built only"**.
8. Near R0 (7.5-9 kpc) an independent non-Monte-Carlo calculation differs by +4.4, +1.1, +1.5 km/s, traced to five stars
   with parallax signal-to-noise near 1.5 that dominate the frozen Monte Carlo's variance; the DR3 gate run has the same,
   so it is a property of the estimator, not of DR4.
9. Transport check: the same proper-motion files were rebuilt from ESA's bulk-download repository with SPM1's unmodified selection code; byte-identical (sha256 171a0fca8a5b30cd and 49bb0fcf21627bba on both sides; all 484 query batches, 261,637 rows, agree row for row). DR4BLK1 M1, TRANSPORT IDENTICAL (origin 1f83bae0b7).
