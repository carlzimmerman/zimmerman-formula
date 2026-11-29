# OCS1R_blind_independent_outer_shear: Planck x HSC-Y3 NO VERDICT [CELL-DEPENDENT] [FRAGILE] (form B ABOVE the data, Z_out -1.9 to -2.2); ACT x HSC-Y3 STILL FAILS [FRAGILE] (+0.18 to +0.21 dex). The row-20 SHAPE failure DOES NOT REPLICATE on either stack (both [FRAGILE])

BLIND. Criteria: `FROZEN_CRITERIA.md`, written before any model was computed against these data, no amendment. Scripts: `scripts/extract_data.py` (data), `ocs1r_inputs.py` (external clusters), `ocs1r_formb.py` (the record's chain, BASE), `ocs1r_grade.py` (statistics, words). Numbers: `extract.out`, `ocs1r_extracted.json`, `formb_run_fs*.json`, `ocs1r.out`, `ocs1r_results.json`. kappa = 1/2 and X FITTED. Cold dark energy, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. Not committed.

## Data
No tables are published. Points come from the vector PDF figures in the arXiv sources (PyMuPDF drawing list: marker centres, error-bar ends, axes calibrated on major ticks, fit residual <= 0.004 pt, under 0.001 dex). ACT: fig. 7 (three z bins, 18 radial bins). Planck: `single_mass_bin_NFW_vs_DE.pdf` (random-subtracted, 14 points). Checks: error-bar linear midpoints equal the marker centres to 2.5e-6 dex; ACT's residual panel reproduced from the extracted points and best-fit curve at 26 bins, max |d| 0.000. Errors are diagonal only (no covariance published in numbers).

## Known answers (all PASS)
KA1: G-OUT-M3 pred 1.0403, Z +4.408 / +4.074 (f* 0.034), +4.130 / +3.809 (f* 0.0615); X-COP +0.013, 0.075. KA2: M3's 2.06-3 Mpc bin pred 0.927 (M3A1 0.93). KA3: external path = grader's per-cluster lensing mass for all 109 M3 clusters, |d| 0. K-PROJ 1.2e-3; K-NFW 1.2e-5 (the x = 1 grid point, the analytic formula's removable singularity, was skipped). Twins: NULL 0; INJ returns +0.240 / +0.237-0.240; NOCOLD moves r_out by +0.77 to +0.79 dex.

## Form B, primary (line H at the SZ mass), four cells f* {0.034, 0.0615} x h {0.672, 0.686}
| | r_out 2-3 Mpc (dex) | Z_out | 1-3 Mpc slope, data - B | r_norm (dex) | Z_norm | INJ power |
|---|---|---|---|---|---|---|
| Planck | -0.092 to -0.107 (+-0.048) | -1.92 to -2.24 | -0.10 to -0.12 (+-0.17) | -0.040 to -0.048 (+-0.053) | -0.75 to -0.90 | 8.1-8.3 |
| ACT combined | +0.177 to +0.206 (+-0.037 / 0.049) | +3.9 to +5.1 | +0.21 to +0.22 (+-0.20) | +0.044 to +0.063 (+-0.046 / 0.056) | +0.95 to +1.12 | 4.1-4.9 |

ACT by z bin (f* 0.034, h 0.672): r_out +0.189 (Z +4.65), +0.178 (+1.82), +0.250 (+0.90); r_norm +0.046, +0.033, +0.203, all |Z| < 1.

## LCDM sanity key (NFW + two-halo at the papers' calibrated masses, h 0.7): PASS on both
Planck r_out -0.044 (Z -0.91), r_norm -0.043; ACT r_out -0.033 (Z -0.68), r_norm -0.033. The papers' own extracted best fits: Planck r_out -0.027, ACT +0.016.

## Words
- **Planck: NO VERDICT [CELL-DEPENDENT] [FRAGILE].** Form B sits above the data at 2-3 Mpc by about 0.1 dex: |Z_out| crosses 2 in two of four cells. Brackets: gas -0.04 and W at lensing mass give PASSES; gas +0.04, H at lensing mass (-0.23 dex, Z -4.8), equal weights and the wide window give STILL FAILS (OVER). **Shape: DOES NOT REPLICATE [FRAGILE]** (Z_norm -0.8; the row-20 shape injected would give +8).
- **ACT: STILL FAILS [FRAGILE].** Data above form B at 2-3 Mpc by +0.18 to +0.21 dex, Z +3.9 to +5.1, carried by the low-z bin. H at the lensing-calibrated mass gives PASSES (+0.056, Z +1.5). **Shape: DOES NOT REPLICATE [FRAGILE]** (Z_norm about +1.0; power 4.1-4.9); the wide window 1.4-4.2 Mpc gives Z_norm +2.40 (REPLICATES).

## Reading
The row-20 failure is a SHAPE failure: flat outer signal while the prediction falls, with the inner part fitting. On these two independent stacks, with the normalisation at 0.5-1.4 Mpc taken out, the outer residual is +0.04 to +0.06 dex on ACT and -0.04 to -0.05 dex on Planck. Both are within 1 sigma of zero, and each stack had the power to see a +0.24 dex shape at 4-8 sigma. **So the row-20 shape failure does not replicate at the frozen windows.** The ACT STILL FAILS is a level offset that is already present at 0.5-1.4 Mpc, so it is a gas and mass scale question: it flips to PASSES with lensing-calibrated masses, and Planck flips the other way. The levels depend on the gas line and mass scale, and that is where the FRAGILE tags come from. The shape does not.

## Limits
1. Diagonal errors only. Correlation 0.3^|i-j| (reported) changes nothing material.
2. ACT has no published cluster list. One cluster per bin at the mean SZ mass and z_eff, with spread brackets that do not change the word.
3. Gas comes from FR1's hydrostatic line, not measured gas. SZ masses are read as hydrostatic.
4. The outer window holds 1 point (Planck) and 1-2 points per ACT bin. The wide window moves the ACT shape Z to +2.4: one bracket, not graded.
5. No miscentring or reduced-shear term on form B (the record's chain at these radii).
6. OTA1's turnaround rule was not run; this grades BASE, as row 20 does.
