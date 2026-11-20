# CAG1: the about 0.2 dex eRASS1 x HSC cluster amplitude gap, decomposed into input assumptions. Frozen word: CLOSED [FRAGILE]. In plain terms, supported input corrections remove 0.105 dex (44 %) of form B's +0.239 gap. A central +0.143 dex remains, but it is no longer significant (Z +1.7) once the input systematics are counted. Same rules for both sides: a NON-lensing LCDM fed the same catalogue gas is low by the same +0.237 dex. LCDM's pass on these clusters is circular, because its masses are lensing-calibrated.

Criteria: `FROZEN_CRITERIA.md`, frozen before any effect was computed on any model (sha256 and UTC time in `FROZEN_SHA256.txt`). No amendments. The lane is not blind, since ESH1's result was known. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. The scorecard is not edited, no rule is adopted, nothing is committed.

## Verdict
- **The frozen word is CLOSED [FRAGILE].** R = G0 - Delta_in - Delta_d = 0.2390 - 0.1056 - (-0.0096) = **+0.143 +- 0.084 dex (Z +1.71)**. At h 0.686, R is +0.156, still CLOSED.
  - The word comes from the error, not from the central value. sigma_R is dominated by the gas-normalisation range: the same-cluster cross-calibrations and the population gas fractions disagree, giving a half range of 0.067 dex.
  - **FRAGILE.** Each of these, taken at its low end, turns the word to ROBUST (R +0.17): the gas normalisation (ACCEPT end), the stars (f*,500 0.010), and the photo-z (CC masses 1.11).
  - Honest reading: **about 60 % of the gap survives on central values (+0.14 dex), but at under 2 sigma.** This is neither a clean ROBUST nor a clean closure.
- **Same rules for both sides.** Fed the identical catalogue gas through the identical gas profile, LCDM with its own universal gas fraction (f_gas,500 0.131: The300 depletion minus stars, Eckert et al. 2019) is low by **+0.237 dex**. Form B is low by +0.239. After the same supported corrections LCDM-gas is still at +0.203 (+0.193 before the data side), with no stellar term to help it.
  - LCDM passes only with lensing-calibrated masses: LCDM-cat -0.019, LCDM-WL -0.040. Both are circular here. The catalogue M500 come from a count-rate relation calibrated on HSC, DES and KiDS shear, and the HSC part includes these clusters.
  - With hydrostatic-like masses (catalogue M500 x 0.8), LCDM is at +0.054. With the eRASS1 WL/HSE ratio of 2.1 (arXiv 2411.09735, bracket) it is at +0.227.
- **What this means for the record.** The deficit is largely the eRASS1 catalogue gas fraction itself. The median MGAS500 / M500 is 0.080 at 3.2e14 M_sun, against 0.106 (HSC-XXL, WL masses) and 0.131 (LCDM universal). Any model that predicts lensing from the measured baryons misses by the same amount. A model fed lensing masses does not. Form B's remaining +0.14 is mostly the same gas-to-lensing-mass mismatch that LCDM-gas shows: LCDM-gas keeps +0.19 after the gas correction, and form B has stars to add on top.

## Decomposition (H-Z combined; outer band 1.9-3.05 h70^-1 Mpc; Delta > 0 closes form B's gap; base cell canonical / f* 0.034 / h 0.672, G0 +0.2390 +- 0.0278)
| effect | status | form B Delta central [low, high] (dex) | form B anchor 0.5-1.4 | LCDM-gas Delta | LCDM-cat Delta | support |
|---|---|---|---|---|---|---|
| G1 gas normalisation (x 1.091 / 1.012) | SUPPORTED | **+0.040** [+0.011 ACCEPT, +0.145 HSC-XXL] | +0.034 | +0.044 [+0.013, +0.161] | 0 | record C3d same-cluster: ACCEPT 1.034 (N 51), X-COP 1.236 (N 5), combined 1.091; eROSITA 0.5-2 keV L about 15 % below Chandra (about 7 % gas; Bulbul+24); HSC-XXL f_gas(10^14.5) 0.106 vs catalogue 0.080 |
| G2 aperture: R500 from WL-calibrated M (Okabe ratio 0.949 +0.059 -0.053) | SUPPORTED, c 0 | 0 [-0.005, +0.000] | | [+0.001, -0.000] | (circular input) | Okabe+25; bracket M_HSE = M/2.1: -0.044 |
| G3 tail slope beyond R500 (record's X-COP 2.777) | SUPPORTED, c 0 | 0 [+0.002, -0.006] | | 0 | 0 | the record's X-COP range 2.676-3.071 (Ghirardini+19 data) |
| G4 no gas beyond 1.5 R500 | BRACKET | -0.011 | +0.001 | 0 | 0 | no measurement of these clusters beyond R200 |
| G5 clumping / constant-T emissivity / Eddington | SUPPORTED range, c 0 | 0 [-0.025, +0.012] | | [-0.027, +0.014] | 0 | Bulbul+24: constant T, no clumping correction; central already inside G1's cross-calibration |
| S1 stars: BCG + ICL + satellites, K18 at catalogue M500 (median f* = M*/M_gas 0.204, 16-84 0.12-0.33) | SUPPORTED | **+0.073** [+0.042 (f*,500 0.010), +0.095 (0.020)] | +0.066 | n/a (in f_gas,univ) | 0 | Kravtsov+18 Table 2 (21 clusters); Eckert+19 f*,500 0.015 +- 0.005; the record's f* 0.034-0.0615 is 3-6 times below K18 for gas-poor eRASS1 clusters |
| **joint G1 + S1 (one run)** | | **+0.106** (h 0.686: +0.105) | +0.093 | +0.044 | 0 | |
| D1 photo-z / dilution / contamination | SUPPORTED | -0.010 [-0.035, +0.015] | | same | same | Okabe+25 Pz vs CC masses 1.030 +0.081 -0.076 |
| D2 shear m residual | SUPPORTED | 0 +- 0.004 | | same | same | |
| D3 miscentring (d_off 38 kpc) | SUPPORTED | 0 [-0.005, 0] | | same | same | Okabe+25 |
| D4 reduced shear | SUPPORTED | 0 +- 0.01 | | same | same | ESH1 |
| D5 stacking weights (n(z) z0 0.5-0.7, cut z_l + 0.1-0.3), computed | SUPPORTED | 0 [-0.003, +0.002] | | same | same | |
| D6 12 poor-fit clusters excluded (lensing-side selection) | BRACKET | 0 [-0.020, 0] | | same | same | ESH1 A2 (widens the gap) |
| **residual** | | **+0.143 +- 0.084** | +0.115 (anchor, joint) | **+0.203** | -0.009 (circular) | |

Reported only: G1 at its HSC-XXL end together with S1 central gives R +0.055. LCDM-gas with the empirical f_gas 0.106, which is itself WL-calibrated, sits at +0.115 base and +0.073 after G1.

Every data-team assumption on the shear side (D1-D6) either does nothing or widens the gap. **All of the reduction is on the baryon-input side: gas normalisation +0.04, stars +0.07.** The record's chain uses a stellar share (f* 0.034) that is too low for gas-poor eRASS1 clusters. This is the largest single supported item.

## Checks
| check | result |
|---|---|
| KA: re-run reproduces ESH1's four cells and LCDM-cat | +0.2390 / +0.2516 / +0.2251 / +0.2379 vs stored +0.2392 / +0.2519 / +0.2253 / +0.2380; LCDM-cat -0.0185 vs -0.0185: PASS |
| KF: footings | canonical vs alt profile max rel diff 0: one profile serves both, PASS |
| KS: f* units | K18 M*/M_gas median 0.204 (0.189 after G1), inside 0.08-0.40: PASS |
| MUTATE (wrong-sign inputs: gas x 1.012/1.091, f* 0) | Delta_in +0.106 -> -0.058; R +0.143 -> +0.307 (moves 0.164 > 0.05): BITES |
| Hand estimate | Delta_in +0.11 predicted, +0.106 found. R predicted +0.14 +- 0.06 (ROBUST), found +0.143 +- 0.084. The larger sigma (the G1 range) flips the frozen word to CLOSED. LCDM-gas predicted +0.13 to +0.15, found +0.237: the gas-profile aperture iteration lowers M500 further. |

## Limits
1. Literature numbers from WebFetch (Bulbul+24 method, HSC-XXL f_gas via arXiv 2512.02954, the 2411.09735 WL/HSE ratio) are provisional under the record's rule. Kravtsov+18 and Eckert+19 were read from the PDFs.
2. K18 stellar masses are tied to hydrostatic / Y_X M500. Applying them at the WL-calibrated catalogue M500 may overstate M* by about 0.03 dex (slope 0.59), which is about -0.01 on S1. The scatter is 0.11 dex per cluster.
3. G1's central (1.091) is the record's own small same-cluster set: 51 ACCEPT inner-shell comparisons and 5 X-COP clusters. Its range is wide and asymmetric, and it sets the frozen word.
4. Gas beyond R200 out to turnaround is unmeasured for these clusters (G4 is a bracket only). Form B's outer level depends on it at the 0.01 level here.
5. Errors are diagonal (ESH1 limit 1). Ranges are added in quadrature as if independent.
6. LCDM-gas uses the record's beta + X-COP-tail gas profile to set its aperture, on the same footing as form B. A different profile would move its M500 slightly.

## Run (from this folder; 1.3 MB downloaded to `_external_data/cag1/`: arXiv 1401.7329 and 1805.00034 PDFs + text)
```
python3 -I cag1_effects.py            # 36 s wall (32 s CPU), one process -> cag1_results.json, cag1.out
python3 -I cag1_effects.py --mutate   # 36 s -> cag1_results_MUTATE.json, cag1_MUTATE.out
```
It reuses `../ESH1_erass1_independent_shear_outer/esh1_grade.py`, read-only: the script execs the text up to the read-out, and nothing is written there. ESH1 in turn uses OCS1's predictor.
