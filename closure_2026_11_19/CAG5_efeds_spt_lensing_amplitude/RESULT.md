# CAG5: the gap SCALES WITH MASS, not with redshift. It grows toward group masses (eFEDS: +0.44 dex at 2e14, +0.66 at 5e13) and vanishes on massive SPT clusters out to z 1.1 (HST shear, Chandra gas: L_S +0.01 +- 0.07, PASSES). Across all points the gap follows the measured gas fraction.

Frozen answer line met: **GAP SCALES WITH MASS**. The cross-sample mass slope is b = -0.61 +- 0.14 dex per dex (Z -4.3, called). Within eFEDS alone it is -0.36 +- 0.15 (Z -2.5, hinted). The sign means the gap grows toward low mass. **No redshift trend** was found in any of the three tests (Z -0.6, -1.1, -0.4).

Criteria: `FROZEN_CRITERIA.md`, frozen before any model was compared with data (hash and time in `FROZEN_SHA256.txt`; re-checked OK at the end). `AMENDMENTS.md` A1 was logged after extraction and before any model was run. It covers S1 membership (13 clusters) and one cluster with no stellar mass.

Not blind: ESH1 and OCS1 were known. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. No scorecard row is edited and nothing is committed. Sibling samples were not used: LoCuSS, CCCP, WtG, HSC-XXL per cluster, CLASH.

## Data
- **E1 eFEDS x HSC, relation level.** Chiu et al. 2022 (A&A 661 A11, arXiv 2107.05652), weak-lensing-calibrated:
  - M_g(<R500) from eq. 70, at the true M500.
  - Mean weak-lensing-equivalent NFW mass M_WL = b_WL(M500, z) M500 from eq. 45, with DK15 concentration.
  - Band: 0.714-3.05 Mpc, inside the paper's shear fit range.
  - Errors: Monte Carlo over the relations' parameters, treated as independent, which is conservative.
- **S1 SPT x HST, per cluster.** 13 clusters at z 0.58-1.13 with M500,SZ of 3.4e14 to 1.1e15:
  - Lensing: Schrabback et al. 2021 (arXiv 2009.07591) "biased ML" NFW M500c. These are the fitted shear masses, before any mass-bias correction. Table 7 (X-ray centres) for mosaic clusters, Table 9 for the one single-pointing cluster.
  - Gas: Chiu et al. 2018 (arXiv 1711.00917) Chandra M_ICM within R500,SZ.
  - Bands: 0.5-1.5 Mpc (0.5-0.9 Mpc for the single pointing).
  - Each model is turned into an NFW-equivalent mass in the same band. The sample statistic is L_S = log10(sum M_WL / sum M_eq), with a bootstrap error.
- **Shape is NOT EVALUABLE on both datasets.** E1's data side is an NFW by construction, and S1's shear stops at 1.5 Mpc. Only the level is graded.
- **(c) Other eROSITA/XMM group stacks:** none outside sibling samples. HSC-XXL belongs to CAG2. Akino et al. 2022 (HSC-XXL) is used only for the measured-stars bracket.

## Table by mass and redshift (form B: four cells f* x h; footings identical, max |dL| 0)
| dataset | M500 [M_sun] | z | f_gas | form B L (dex) | +- | word | measured stars | LCDM same-rules L / word | Newton L |
|---|---|---|---|---|---|---|---|---|---|
| E1 eFEDS | 5e13 | 0.35 | 0.042 | +0.64 to +0.67 | 0.123 | NO VERDICT (no power) [FRAGILE] | +0.42 (f* 0.56) -> STILL FAILS | +0.45 STILL FAILS | +1.31 |
| E1 eFEDS | 1e14 | 0.35 | 0.047 | +0.54 to +0.56 | 0.090 | STILL FAILS | +0.36 | +0.37 STILL FAILS | +1.25 |
| **E1 eFEDS (pivot)** | **2e14** | **0.35** | **0.054** | **+0.43 to +0.45** | **0.074** | **STILL FAILS** (Z +6.0) | +0.29 | +0.29 STILL FAILS | +1.20 |
| E1 eFEDS | 5e14 | 0.35 | 0.064 | +0.29 to +0.32 | 0.082 | STILL FAILS | +0.21 | +0.21 STILL FAILS | +1.13 |
| E1 eFEDS | 2e14 | 0.15 | 0.051 | +0.47 to +0.50 | 0.094 | STILL FAILS | +0.33 | +0.33 STILL FAILS | +1.25 |
| E1 eFEDS | 2e14 | 0.6 | 0.057 | +0.39 to +0.42 | 0.094 | STILL FAILS | +0.27 | +0.25 STILL FAILS | +1.16 |
| E1 eFEDS | 2e14 | 0.9 | 0.060 | +0.36 to +0.39 | 0.139 | NO VERDICT (no power) | +0.25 | +0.21 STILL FAILS | +1.11 |
| *ESH1 eRASS1 x HSC (stored, 1.9-3.05 Mpc)* | *2.3e14 / 3.5e14 / 4.5e14* | *0.15 / 0.33 / 0.53* | *0.070 / 0.086 / 0.097* | *+0.29 / +0.17 / +0.19* | | *STILL FAILS* | | *LCDM passes* | |
| **S1 SPT x HST, all 13** | 4.6e14 (WL), 5.2e14 (SZ) | 0.85 | 0.12 | **-0.01 to +0.03** | 0.074 | **PASSES** (Z +0.1) | -0.02 | -0.02 PASSES | +1.26 STILL FAILS |
| S1 z <= 0.9 (9) | 4.9e14 | 0.75 | 0.12 | -0.01 to +0.03 | 0.090 | PASSES | -0.01 | -0.02 PASSES | +1.28 |
| S1 z > 0.9 (4) | 4.5e14 | 1.07 | 0.12 | 0.00 to +0.03 | 0.142 | NO VERDICT (no power) | -0.02 | -0.01 NO VERDICT | +1.24 |

Brackets that keep every word, central cell:
- E1 pivot: gas x 10^+-0.04 gives +0.39 / +0.49. Using the R > 0.2 h^-1 Mpc b_WL set gives +0.44.
- S1 all: gas +-0.04 gives -0.05 / +0.06. SZ centres (Table 8) give -0.03. LCDM Y_b 0.85 / 0.95 gives -0.04 / +0.01.
- The only FRAGILE flag is the 5e13 cell: its error, 0.123, sits just over the no-power line, and with measured stars it reads STILL FAILS.

Per-cluster S1 ratios r = M_WL / M_eq(form B) run from 0.53 (J0102-4915, f_ICM 0.20) to 4.0 +- 1.9 (J2342-5411, f_ICM 0.075). The low-gas-fraction clusters sit high here too.

## Trends
- **E1** (same Monte Carlo draws):
  - Mass: s_M = -0.357 +- 0.145 per dex (Z -2.5, hinted). With measured stars it is -0.21 +- 0.14.
  - Redshift: s_z = -0.51 +- 0.81 per dex in (1+z) (Z -0.6, none).
  - LCDM same-rules shows the same direction, -0.24 +- 0.05.
- **S1** (weighted least squares on r_i): -0.55 +- 0.48 per dex in M_ICM (Z -1.1) and -2.1 +- 1.8 in log10(1+z) (Z -1.1). No trend is detected over a narrow mass range.
- **Cross-sample** (secondary; the methods differ). Points: ESH1 three bins, E1 at 2e14 and at 5e13, S1 z <= 0.9 and z > 0.9. Fit: L = +0.34 - 0.61 (+-0.14) log10(M/2e14) - 0.17 (+-0.44) log10((1+z)/1.35), chi2 4.6 / 4. The mass slope is **called**; the redshift slope is not.
- **Descriptive, not a frozen line:** against the measured gas fraction, L = +0.23 - 1.26 (+-0.23) log10(f_gas/0.08), chi2 1.4 / 5. A single gas-fraction axis fits all seven points better than mass and redshift together.

## Reading
- **The ~0.2 dex gap is not a universal offset.**
  - It is about +0.3 to +0.45 dex on eROSITA-selected clusters at 2-5e14 and grows to about +0.65 dex at 5e13.
  - It is absent on SPT clusters at 3-11e14 and z 0.6-1.1, where HST shear and Chandra gas give L_S of about 0.
  - Form B's level is set by the measured gas, so the gap tracks the measured f_gas: about 0.04-0.06 in eFEDS, 0.07-0.10 in eRASS1, and about 0.12 for SPT/Chandra (within R500,SZ).
- **Same rules on both sides.** LCDM's same-rules baryon-closure test (M = M_b / (0.9 x 0.157)) fails on eFEDS in the same direction:
  - +0.29 at the pivot and +0.45 at 5e13.
  - It passes on SPT.
  - LCDM's own lensing-calibrated fits pass everywhere by construction.
  
  LCDM covers the group shortfall with feedback that moves gas beyond R500. That is a fitted ingredient, not a same-rules prediction. Form B's chain extrapolates the gas outward from M_g(<R500), so gas moved outward without being counted would hurt it the same way. Diagnosing that belongs to CAG3, and nothing here tests it.
- **Confound, stated plainly.** Every low-mass point uses eROSITA gas (eFEDS, eRASS1), and the passing high-mass points use Chandra gas within R500,SZ. Instrument or method gas calibration (CAG1's red-team item) and mass are not separated here. The within-eFEDS mass slope, which uses a single instrument, is hinted (Z -2.5), not called.
- **No redshift dependence is seen.** eFEDS z from 0.15 to 0.9 at fixed mass is flat within errors. SPT at z > 0.9 has no power alone, and its central value matches z < 0.9.

## Checks
| check | result |
|---|---|
| KA1 eFEDS f_ICM at the pivot from eq. 70 | 0.0540 against the paper's 0.053 (PASS); b_WL at pivot and z 0.6 = A_WL |
| KA2 M200c to M500c (DJ19) against tabulated M500c, 27 rows | median 0.999 (PASS) |
| KA3 Chiu 2018 R500 in arcmin, recomputed | median 0.983 (PASS) |
| KA4 wrapper against OCS1 `formb_profile` | identical (PASS) |
| KA5 NFW band inversion returns the input mass | max 4e-8 (PASS); E1 LCDM-WL = 0 by construction |
| footings canonical against alt | max \|dL\| 0 (one profile serves both, as in OCS1 / ESH1) |
| MUTATE M1 (E1 pivots read without h) | pivot L +0.440 -> +0.203 (BITES) |
| MUTATE M2 (S1 data band in h^-1 Mpc) | L_S +0.006 -> -0.223 (BITES) |
| M3 (M_ICM permuted, reported) | rms log r 0.249 -> 0.425 (+0.175) |

## Limits
1. **E1 is relation level, not a measured profile.** It compares the published weak-lensing-calibrated mean relations. Their intrinsic scatter is ignored, and so are the parameter correlations, which makes the errors conservative. NFW without a 2-halo term understates the data side at 2-3 Mpc for groups, so form B's E1 gap is if anything understated.
2. **S1 is small.** It has 13 clusters with large per-cluster lensing errors (40-60 %). Its gas is measured inside R500,SZ, a larger radius than the WL R500 by about 4 % in radius, because the SZ masses run about 13 % higher than the WL masses. Two-thirds of S1 has z <= 0.9.
3. **Stars.** The primary chain takes them from the record's f* cells. Measured stars (Akino relation for eFEDS, Chiu 2018 M_star for SPT) lower E1 by 0.1-0.2 dex and change no word except making the 5e13 cell STILL FAILS.
4. **The cross-sample fit** mixes three methods: a measured stacked profile (ESH1), relations (E1) and per-cluster NFW masses (S1), with diagonal errors.
5. **Not used:** the eFEDS stacked shear figure (fig. 11), DES Y3 SPT (Bocquet 2024; no per-cluster masses) and Megacam SPT (Dietrich 2019). They were not fetched, to stay within the disk budget.

## Run (from this folder; 7.7 MB of ar5iv text renders in `_external_data/cag5/ar5iv/`)
```
python3 -I cag5_extract.py ../../_external_data/cag5/ar5iv   # <1 s  -> cag5_spt.json, extract.out
python3 -I cag5_grade.py                                      # 28 s  -> cag5_results.json, cag5.out
python3 -I cag5_grade.py --mutate                             # 18 s  -> cag5_results_MUTATE.json, cag5_MUTATE.out
```
The ar5iv HTML pages fetched were 2107.05652, 2207.12429 (read only, not used), 1611.03866 (read only), 2009.07591, 1711.00917 and 2111.10080. Each was converted to text with a one-line HTML stripper, run with `python3 -I`.
