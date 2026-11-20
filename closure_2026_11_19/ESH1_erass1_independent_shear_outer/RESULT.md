# ESH1: the same eRASS1 clusters on independent shear (HSC-SSP). Row 20's flat outer SHAPE does NOT replicate (PASSES). Its LEVEL deficit DOES replicate (STILL FAILS, +0.24 dex, not FRAGILE), and it reaches inward to 0.5-1.4 Mpc. LCDM passes both.

Criteria: `FROZEN_CRITERIA.md`, frozen before any model was compared with these data (hashes and time in `FROZEN_SHA256.txt`; re-checked OK at the end).
Amendments: `AMENDMENTS.md`. A1 was logged before any comparison: one cluster has no catalogue gas mass and is dropped from every model stack. A2 is POST HOC: a 75-cluster bracket that includes the 12 poor-fit clusters; it is reported only and changes no word.
The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. Row 20 and the scorecard are not edited, and nothing is committed.

## Data
- **HSC (graded).** Okabe et al. 2025, A&A, arXiv 2503.09952: eRASS1 primary clusters x HSC-SSP S19A shear, with a per-cluster table of name, z, richness and NFW weak-lensing masses.
  - All 63 association clusters match the eRASS1 primary catalogue v3.2 by name.
  - 41 of the 63 lie in the record's M3 MGAS500 range (12, 15 and 14 in the z bins 0.1-0.2, 0.2-0.4 and > 0.4).
  - Points were read from the vector figures (`esh1_extract.py`, OCS1's `pdfvec.py`; axis residuals 2e-5 dex or less):
    - **H-Z**: fig. 6, three z bins with 26, 20 and 17 clusters, 12 bins each. This is the primary dataset.
    - **H-A**: fig. 5, all 63 clusters, 6 bins. A cross-check on the same clusters.
  - The observable is the stacked reduced-shear Delta Sigma_+, with r in h70^-1 Mpc.
- **DES Y3** (Grandis et al. 2024): the only public profile figure is the raw |g_t| with no error bars, binned by richness. **NOT EVALUABLE.** A descriptive read is below.
- **KiDS team** (Kleinebreil et al. 2024): same shear as the record's stack, but an independent pipeline. Their figure compares DES with KiDS on the same 125 clusters. Descriptive only.

## Verdicts: HSC (form B is identical on both footings, as checked below)
| dataset (word per footing: canonical = alt) | SHAPE A = L_out - L_anc (dex) | Z_A | power for the row-20 shape | LEVEL L_out (2-3 Mpc) | Z_out | form B word: shape / level |
|---|---|---|---|---|---|---|
| H-Z z 0.1-0.2 (26) | +0.045 to +0.047 +- 0.047 | +1.0 | 3.4 sigma | +0.28 to +0.30 +- 0.04 | +5.4 to +5.8 | PASSES / STILL FAILS |
| H-Z z 0.2-0.4 (20) | +0.003 to +0.006 +- 0.063 | +0.1 | 2.5 sigma | +0.16 to +0.18 +- 0.05 | +2.5 to +2.9 | PASSES / STILL FAILS [FRAGILE] |
| H-Z z > 0.4 (17) | +0.003 to +0.006 +- 0.085 | +0.1 | 1.9 sigma | +0.17 to +0.20 +- 0.07 | +2.1 to +2.4 | PASSES / STILL FAILS [FRAGILE] |
| **H-Z combined (primary)** | **+0.025 to +0.028 +- 0.034** | **+0.8** | **4.7 sigma** | **+0.225 to +0.252 +- 0.028** | **+8.1 to +9.1** | **PASSES / STILL FAILS (not FRAGILE)** |
| H-A all 63 (cross-check) | +0.026 to +0.029 +- 0.034 | +0.8 | 4.7 sigma | +0.220 to +0.246 +- 0.028 | +6.1 to +6.7 | PASSES / STILL FAILS (not FRAGILE) |
| *record's KiDS M3 stack (row 20)* | *+0.16* | | | *+0.24* | *+4.4* | *FAILS* |

Ranges run over the four cells f* {0.034, 0.0615} x h {0.672, 0.686}. The FRAGILE flags in the two higher-z bins come from the OTA1 rule, gas x 10^0.04, or dropping the one cluster whose redshift differs between the table and the catalogue; each of those turns that bin's level word to PASSES. No bracket flips the combined words.

Other models on H-Z combined:
| model | shape A | level L_out | word |
|---|---|---|---|
| LCDM-WL (paper's NFW masses + 2h) | -0.038 (Z -1.1) | -0.040 (Z -1.4) | PASSES / PASSES |
| LCDM-cat (catalogue M500, Diemer19 c, + 2h) | -0.024 (Z -0.7) | -0.019 (Z -0.7) | PASSES / PASSES |
| Newton on baryons | -0.100 (Z -2.9) | +0.99 (Z +36) | NO VERDICT / STILL FAILS |

Brackets on the central cell (canonical, f* 0.034, h 0.672), H-Z combined and H-A:
- equal weights: H-A L_out +0.144 (Z +4.4).
- OTA1 rule: A -0.006 to -0.040 by bin; H-A L_out +0.188.
- gas x 10^{+-0.04}: L_out moves by -0.05 to +0.05.
- reduced shear off: change of 0.01 or less.
- A2 (post hoc, 75 clusters including the poor-fit): L_out +0.243 to +0.270 (STILL FAILS), A +0.06 (PASSES).

## Reading
- **Row 20's shape failure (the flat 2-3 Mpc profile) is specific to the graded KiDS stack.** These are the same eRASS1 population and mostly M3-like clusters, but on HSC shear. Outer minus anchor is +0.03 +- 0.03 dex, against +0.16 on the KiDS stack. HSC had 4.7 sigma of power to see the row-20 shape. In the same bands the HSC slope is -0.99, against form B's -1.06 and LCDM's -0.91 to -0.94; the KiDS M3 stack's slope is -0.39 +- 0.33.
- **The amplitude deficit is real on independent shear and is not confined to the outskirts.** Form B sits 0.22-0.25 dex below HSC at 2-3 Mpc and 0.17-0.26 dex below at 0.5-1.4 Mpc (by bin). The gas masses here are the catalogue's measured MGAS500, the same input the record's chain uses, so OCS1's f_gas escape does not apply.
  - LCDM at the catalogue M500 fits HSC within 0.02-0.04 dex at both radii.
  - On KiDS the record's middle bins sat near form B. RT20 found LCDM over the KiDS MID band by 0.09 dex.
  - The KiDS team reports HSC above KiDS by 21 +- 8 % on shared clusters. That suggests the KiDS stack is low in the middle, which hid the deficit there.
- **For row 20:** the outer-SHAPE reading does not survive independent shear. A LEVEL failure of the same size (+0.24 dex) does survive. It is not FRAGILE, it is seen in all three z bins, and it extends inside 1.4 Mpc. So the honest reading moves from "the outskirts are too flat" to "form B's cluster lensing amplitude at 0.5-3 Mpc is about 0.2 dex low for eRASS1 clusters on HSC."

## Descriptive only (NOT EVALUABLE)
- **DES raw g_t** (`esh1_aux.out`). The anchor-to-outer slope in the two richest bins (lambda > 38, all z) is -0.65 to -0.94, with a mean of -0.78. It is flatter than HSC's -0.99, but has no errors, no contamination correction, and is a richness-selected stack (projection flattens it). It sits between the KiDS M3 stack and HSC.
- **KiDS team, (DS_DES - DS_KiDS) / DS_DES on 125 shared clusters.** At R <= 1 h^-1 Mpc the value is +0.19 +- 0.10. At R >= 1.6 h^-1 Mpc (2.3 Mpc and beyond) it is -0.08 +- 0.12. DES does not see significantly less outer signal than KiDS.

## Checks
| check | result |
|---|---|
| KA1: LCDM-WL on H-A, anchor band | L_anc -0.016 dex (PASS) |
| KA2: paper's fig. 12 single-NFW curve (c200 1.16) | shape rms 0.0004 dex (PASS) |
| KA3: wrapper vs OCS1 `formb_profile` | identical (PASS); OCS1's K1 stored M3 2.06-3 Mpc prediction is 21.52 |
| KW: lensing-weighted mean z | 0.203, against the paper's 0.21; poor-fit 0.188, against 0.19 (PASS) |
| footings | alt vs canonical form B profile max relative difference 0, so one profile serves both |
| MUTATE-R (radii read as h = 1) | H-A L_out +0.234 -> +0.390 (BITES) |
| MUTATE-GAS (MGAS500 permuted) | H-Z z1 L_out +0.291 -> +0.057, z3 +0.187 -> +0.466 (BITES) |
| A1 (no-gas cluster) | LCDM-WL shift 0.006 dex or less |

## Limits
1. Errors are diagonal; the paper's covariance includes LSS. Because positive correlation between bins shrinks the error on A, sigma_A is conservative and the level Z is optimistic.
2. Stack weights come from a model HSC n(z) with a sharp z_l + 0.2 cut. KW holds, and the equal-weights bracket keeps every word.
3. The 63-cluster stacks exclude the 12 poor-fit clusters, which is a lensing-signal selection. The post hoc A2 bracket that includes them leaves the words unchanged.
4. Miscentring is ignored for every model. The paper finds it small, and it matters most inside 0.5 Mpc.
5. Form B is the record's chain unchanged: BASE, gas +0.005, ZN4 shapes. OTA1 was run as a bracket.
6. DES and the KiDS team are descriptive. No eRASS1 x DES profile with errors is public.

## Run (from this folder; about 4 MB downloaded to `_external_data/esh1/`)
```
python3 -I esh1_inputs.py ../../_external_data/esh1/src_2503.09952/aa53708-25corr.tex      # ~2 s  -> esh1_clusters.json
python3 -I esh1_extract.py ../../_external_data/esh1/src_2503.09952/figs                 # ~1 s  -> esh1_extracted.json, extract.out
python3 -I esh1_grade.py                                                                   # 18 s  -> esh1_results.json, esh1.out
python3 -I esh1_grade.py --mutate-r                                                        # 6 s   -> *_MUTATE_R.*
python3 -I esh1_grade.py --mutate-gas                                                      # 6 s   -> *_MUTATE_GAS.*
python3 -I esh1_aux.py ../../_external_data/ocs1/src_2402.08455 ../../_external_data/ocs1/src_2402.08456/Images   # <1 s -> esh1_aux.json, esh1_aux.out
```
Peak RSS was 0.28 GB. Source of the paper: arXiv e-print 2503.09952.
