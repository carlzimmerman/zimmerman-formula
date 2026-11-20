# CAG2: GAP NOT GENERAL. With measured per-cluster gas, form B gives the weak-lensing mass of massive clusters to within 0.03 dex (LoCuSS, CCCP, CLASH: PASSES). The ~0.2 dex gap comes back only where gas per lensing mass is low (XXL's low-mass half, ESH1's eRASS1 clusters), and LCDM's universal-baryon-fraction test fails there by the same amount.

Criteria: `FROZEN_CRITERIA.md`, frozen before extraction and before any model number (sha256 and time in `FROZEN_SHA256.txt`; re-checked OK at the end).
Amendments: `AMENDMENTS.md`.
- A1 and A2 were logged before any model number: a CLASH name alias, and XXL trends read by halves.
- A3 and A4 are POST HOC diagnostics (eRASS1 gas swap, LCDM trends, ESH1's clusters through this method). They are reported only and change no word.

The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. The scorecard, row 20 and `project_apeiron` are untouched. Nothing is committed.

## Verdict per sample
Statistic: L_S = log10(sum M_lens / sum M_pred) at the paper's aperture, with bootstrap sigma. Ranges run over f* {0.034, 0.0615} x h {0.672, 0.686}. The canonical and alt footings are identical (max difference 0).

| sample (n) | aperture | form B L_S | form B word | Newton on baryons | LCDM baryon-fraction test | rms L_i |
|---|---|---|---|---|---|---|
| S1 LoCuSS (41) | sphere r500,WL | +0.005 to +0.029 +- 0.016 | **PASSES** [FRAGILE: gas x 10^{+-0.04} -> NO VERDICT, over 2 but < 0.12] | +0.83 to +0.85, STILL FAILS | -0.022 to +0.003, PASSES [FRAGILE] | 0.10 |
| S2 CCCP (50) | sphere r500,WL | +0.004 to +0.029 +- 0.020 | **PASSES** [FRAGILE: gas -0.04 -> NO VERDICT, over 2 but < 0.12] | +0.83 to +0.85, STILL FAILS | -0.023 to +0.002, PASSES [FRAGILE] | 0.13 |
| S3 CLASH (19) | sphere r2500,X | -0.021 to +0.002 +- 0.027 | **PASSES** (not FRAGILE) | +0.88 to +0.91, STILL FAILS | +0.008 to +0.033, PASSES [FRAGILE] | 0.11 |
| S4 XXL x HSC (42) | sphere r500,MT | +0.082 to +0.108 +- 0.047 (Z 1.8-2.0) | **NO VERDICT (cells disagree)** | +0.88 to +0.91, STILL FAILS | +0.034 to +0.058, PASSES | 0.40 (low S/N) |
| combined S1-S4 | | **+0.004 to +0.029 +- 0.011** | | +0.85 | -0.001 +- 0.011 | |
| *ESH1 stack (eRASS1 x HSC), for reference* | *ΔΣ 0.5-3 Mpc* | *+0.22 to +0.25* | *STILL FAILS* | | | |

- **Answer (frozen lines): GAP NOT GENERAL.** S1, S2 and S3 have power and read PASSES with L_S < 0.08.
- **Size:** the combined level is +0.015 +- 0.011 (central cell). That is not ESH1's size.
- Every FRAGILE flip goes from PASSES to "NO VERDICT (over 2, offset < 0.12 dex)", because the samples are precise enough that a 0.04 dex gas shift reaches Z = 2. None flips to STILL FAILS.

## Trends (form B, central cell; a trend is called at |Z| > 3)
- **Mass:**
  - S1 and S2: none (slope of L_i on log M_gas -0.12 and -0.09, Z -1.1 and -0.8).
  - S3: called (-0.37 per dex, Z -3.6).
  - S4 halves: called. The high-gas half (median M_gas 2.0e13) reads +0.016, the low-gas half (5e12) +0.349, a difference of -0.33 +- 0.09 (Z -3.7).
  - **LCDM's baryon test carries the same trends** (A3 D2): S3 -0.35 (Z -3.8); S4 halves -0.02 / +0.25 (Z -3.2).
  - So this is the known rise of gas fraction with mass, which any baryon-proportional predictor inherits. It is not specific to the law.
- **Redshift:** none called. S1 Z -1.7, S2 +0.7, S3 -0.8; S4 halves Z -2.3.
- **Dynamical state:** none called.
  - CCCP split at a BCG offset of 0.02 r500: difference +0.05 +- 0.05.
  - CCCP split at K0 70 keV cm^2: difference 0.00 +- 0.04.
  - CLASH, X-ray-selected minus high-magnification: +0.13 +- 0.05 (Z 2.6, only 3 high-magnification clusters).
- **Radius:**
  - CCCP projected masses (Hoekstra 2015): +0.031 in the 0.5 Mpc cylinder and +0.068 in the 1.0 Mpc cylinder, a difference of +0.037 +- 0.010 (Z 3.7, called, small). The sphere at r500 reads +0.015.
  - CLASH: r500 minus r2500 is -0.007 +- 0.011 (none). The r500 gas is extrapolated by the record's shape, so this comparison is model-dependent.
  - Form B gets slightly shorter with radius on CCCP, by about 0.04 dex per 0.5 Mpc. That is far from 0.2.

## Where ESH1's gap comes from (POST HOC, A3 / A4; no word changes)
- **eRASS1 gas equals deep gas on bright clusters.** 15 LoCuSS and 17 CCCP clusters match eRASS1 v3.2. Deep pointed gas over catalogue MGAS500, at the same radius, is +0.015 / -0.007 dex (median). On the same clusters, form B with the eRASS1 gas reads +0.018 +- 0.032 and -0.034 +- 0.028, which PASSES. The catalogue gas is not the problem for massive clusters.
- **ESH1's own clusters, per cluster, reproduce the gap.** ESH1's 62 clusters have per-cluster Okabe 2025 M500WL and catalogue gas. This lane's aperture statistic gives form B +0.206 +- 0.028, so the method sees ESH1's gap. **LCDM's baryon test gives +0.178 +- 0.025 on the same clusters.** Their gas per lensing mass inside r500,WL is 0.082, against 0.127 for CCCP and about 0.13 for LoCuSS.
- **Reading:**
  - The ~0.2 dex is not a fixed shortfall of form B at given baryons. It follows the ratio of gas to lensing mass.
  - Where clusters hold about 0.12-0.13 gas per lensing mass (M500 above about 5e14 M_sun), form B built from measured baryons matches lensing within about 3 %.
  - Where that ratio is low (ESH1's eRASS1 sample, XXL's lower-mass half), form B is 0.2-0.35 dex short. LCDM's universal-fraction reading is short by nearly as much.
  - LCDM passes ESH1 only because its halo mass is not built from the retained gas: it attributes the missing gas to feedback.
  - Form B's cold dark energy share is tied to the baryons counted inside turnaround (fair share X x M_b). So it inherits the depletion.
  - That is the open item. It is a statement about which baryons the cold share tracks, not a rule proposed here.
- **Unresolved.** XXL's high-gas half (median M_gas 2.0e13, similar to ESH1's median 2.4e13) reads +0.02, but ESH1 reads +0.21. Two things differ:
  - ESH1's gas-to-lensing ratio is lower. That could come from catalogue M_gas versus deep XMM, the lensing-mass calibration, or eRASS1 selection at lower mass.
  - D1 tested the catalogue gas only on bright clusters.

## Relation to earlier record work
- **X-COP eta(R500).** Hydrostatic masses, with the old law kernel 1.7-2.1 times short. That is a different predictor and a different mass proxy.
- **XCV1 (caustic masses) and CLS1 (no cluster state).** These ask other questions.
- **ESH1 / OCS1 / RT20 (stacked shear).** No earlier lane graded form B against per-cluster lensing masses with measured per-cluster gas. This lane:
  - qualifies ESH1's level reading: the deficit is sample-dependent and tracks gas fraction;
  - agrees with OCS1's remark that the level "hangs on the gas fraction";
  - leaves RT20's statement intact that no data systematic in the KiDS stack rescues row 20. Row 20's KiDS shape issue is not addressed here.

## Checks
| check | result |
|---|---|
| KA1a: XXL f_gas recomputed from Eckert's r500,MT and M_gas vs tabulated | median abs(ratio - 1) = 0.005 (n 105), PASS |
| KA1b: CCCP sum M_Gas / sum M_WL vs Mahdavi's 0.12 +- 0.01 | 0.127, PASS |
| KA2: ESH1 H-A equal-weight L_out with this wrapper | +0.146 vs stored +0.144, PASS |
| KA3: record projection of an NFW vs analytic projected mass at 0.5 / 1 Mpc | 0.03 % / 0.05 %, PASS |
| KA4: aperture mass vs the record's baryon + cold arrays | identical, PASS |
| extra: NFW(M200c, c200c) at Umetsu's r2500 vs his M2500 | median +0.019, max 0.063 |
| footings | alt equals canonical (fs mode), max difference 0 |
| **MUTATE** (gas shuffled within S1 and S2, seed 7) | rms L_i 0.102 -> 0.158 (S1, +0.056) and 0.126 -> 0.256 (S2, +0.13): **BITES** |

## Limits
1. **Mass range.** S1-S3 are X-ray-luminous, massive clusters. The low-mass regime rests on XXL, where individual HSC masses have S/N around 1-6 and are posterior means with priors. S4 is therefore NO VERDICT, and its trends are read by halves.
2. **Aperture coupling.** S1 and S2 measure gas inside r500,WL, so the gas is correlated with the lensing noise. S3 and S4 use X-ray-defined radii, avoid this, and agree.
3. **Lensing masses are NFW fits** (CLASH: SL + WL). The shape differences between form B and NFW inside r500 enter at the 0.01-0.03 dex level (ESH1 found the shapes compatible).
4. **Stars.**
   - Primary run: the record's f* cells.
   - Measured-stars brackets: LoCuSS M/L_K 0.8; XXL 1 % of M500; CCCP and CLASH f* = 0.12. They move L_S by -0.03 to -0.06 dex, so form B gets closer or slightly over.
   - The intracluster light is not counted separately.
5. **The LCDM test is a same-rules baryon-fraction test** with simulated depletion Y_b = 0.90 at r500 and 0.85 at r2500. It is not LCDM's full halo prediction, which passes ESH1 by construction of its halo mass.
6. **WtG and CHEX-MATE / XMM-HSC are NOT EVALUABLE.** The sources downloaded hold no per-cluster lensing table for WtG, and no public table holding both quantities was within budget.
7. **Cosmologies.** CLASH (Om 0.27) and XXL (0.28) use slightly different cosmologies from the record's h70 / Om 0.3 conversion. The effect is under 1 %.

## Run (from this folder; 15 MB downloaded to `_external_data/cag2/`: 8 arXiv e-prints + 1 VizieR table)
```
python3 -I cag2_extract.py ../../_external_data/cag2      # 0.04 s -> cag2_samples.json, extract.out
python3 -I cag2_grade.py                                  # 39 s   -> cag2_results.json, cag2.out
python3 -I cag2_grade.py --mutate                         # 20 s   -> cag2_results_MUTATE.json, cag2_MUTATE.out
python3 -I cag2_d1.py ../../_external_data/cag2           # 0.7 s  -> cag2_d1.json, cag2_d1.out (A3, post hoc)
python3 -I cag2_d3.py                                     # 0.3 s  -> cag2_d3.json, cag2_d3.out (A4, post hoc)
```
Sources:
- LoCuSS: Mulroy et al. 2019 (arXiv 1901.11276), using Okabe & Smith 2016 lensing and Martino et al. 2014 gas.
- CCCP: Mahdavi et al. 2013 (1210.3689) and Hoekstra et al. 2015 (1502.01883).
- CLASH: Umetsu et al. 2016 (1507.04385) and Donahue et al. 2014 (1405.7876).
- XXL: Eckert et al. 2016 (1512.03814) and Umetsu et al. 2020 (VizieR J/ApJ/890/148).
- WtG sources checked: 1509.01322 and 1509.02162.

All computation was one process, single-threaded.
