# GLC3: where the gas went. Frozen word: DOES NOT CLOSE [FRAGILE: the P24 gas variant BREAKS X-COP; IMF x1.78 stars BREAK KiDS G-OUT-all]

The record's charge (X_nat x baryons inside R2) is recomputed with the measured outskirts gas (model M1, NOT ADOPTED) in place of the beta-model extension beyond R500.
- The gas the record misses beyond R500 is real for groups and small for massive clusters. At log M500 13.4 the record has 64 % less gas inside r_ta than the measured model; at X-COP mass it has 3 % less.
- ESH1's eRASS1 clusters sit at log M500 14.56. For them M1 adds 16 % to M_b,tot but only a few per cent inside R2.
- Result on the primary reading (record charge layout, SBC1 measured stars):
  - HSC L_out goes from +0.152 to +0.141 (STILL FAILS).
  - Row 20 at the M3 tercile's f* goes from +2.51 to +2.27 (still fails).
  - X-COP goes from -0.011 to -0.015.
  - Nothing breaks, and nothing that failed now passes.
- The one variant that does lift the gas-poor clusters is P24, which takes its G200 of about 2 at cluster mass from the eROSITA stack. It brings HSC L_out to +0.054 (passes), but it also lifts X-COP to -0.084 (BREAKS) and LoCuSS / CCCP / CLASH to about -0.11 (STRAINS).

The pushed-out gas is indexed by halo mass, not by gas fraction. At fixed mass it lifts X-COP and the gas-poor eRASS1 clusters together, so it leaves the same gas-fraction split that GPC1 / CAG3 / K2S1 found.

Criteria: `FROZEN_CRITERIA.md`, frozen before any graded number. Hashes and UTC time are in `FROZEN_SHA256.txt`; both re-check OK after the run. Amendments: `AMENDMENTS.md` holds A1 only (KA4 tolerance 1e-3 because the model is read on the record's grid), written before any number.

The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. M1 and its variants are NOT ADOPTED. No rule is adopted. Nothing here says the data favour the framework over LCDM. The scorecard, row 20 and `project_apeiron` are untouched. Nothing is committed. 2.6 MB of paper HTML went to `_external_data/glc3/`.

## Sources and the outskirts gas model
| source | measurement used | halo-mass calibration / LCDM dependence |
|---|---|---|
| X-COP files on disk (11 clusters, x_max >= 1.5) | M_gas(<1.5 R500)/M_gas500, median **1.547** (scatter 0.11), median M500 5.64e14; f_gas(1.5)/f_gas500 ~ 1 | hydrostatic NFW; the ratio is gas over gas |
| Khalil+26, arXiv 2608.17735 (25 2MRS x eRASS1 groups) | f_gas,500 4.32 +- 0.42 % (M500 2.54e13), f_gas,200 5.78 +- 0.69 % (M200 10^13.57): **G200 = 1.957** at x200 1.541; stacked beta 0.38 -> 0.76 +- 0.19 beyond R500 (s = 2.28) | paper's total masses; quoted medians only |
| Popesso+24, arXiv 2411.16555 (eFEDS x GAMA + CHEX-MATE stack) | f_gas,500 = 2.23e-7 M500^0.39, f_gas,200 = 2.09e-6 M200^0.33: G200 2.19 (groups), **1.96 at X-COP mass** (X-COP itself measures 1.55) | optical-luminosity proxy; NFW + Dutton-Maccio conversion (LCDM-dependent) |
| Hadzhiyska+25, arXiv 2507.14136 (ACT kSZ + CMB lensing, DESI LRG) | projected f_gas/f_b ~0.3 inside ~1', ~1 beyond ~5' (2-3 virial radii) at log M_h ~13.2 (M_sun/h) | CMB-lensing HOD masses; halo model |
| DESI DR2 x ACT LRG kSZ I, arXiv 2604.19744 | gas seen to ~3.5 Mpc/h at z 0.8 (qualitative) | HOD |

**Model M1:**
- Inside R500 the record's gas is unchanged.
- Beyond R500, M_gas(<x R500) = M_gas500 [1 + k (x^p - 1)/p] with p = 3 - s.
- (k, s) are linear in log M500 between the K26 group anchor (k 1.888, s 2.28) and the X-COP anchor (k 1.289, s 2.777).
- M500 is taken from the record's own R500.
- Stars are left as in the record: f\* x the record gas profile.

**Variants:**
- P24: P24's G200 at both anchors.
- UP / DN: K26 errors.
- CL: group slope 1.70, set so that gas reaches 0.9 f_b of an NFW mass at 3 R200c (H25's closure). CL uses an LCDM total-mass profile.

**Outskirts table** (z 0.2, f_gas500 from P24, G = M_gas(<x R500)/M_gas500; "miss" = share of the model gas the record lacks; full table in `glc3_outskirts.out`):
| log M500 | record G(1.5) / G(3) / G(r_ta) | M1 | P24 | CL | record misses at R200 / at r_ta (M1) |
|---|---|---|---|---|---|
| 13.0-13.4 (groups) | 1.53 / 2.55 / 3.4-3.6 | 1.89 / 4.16 / 8.7-10.0 | 2.19 / 5.25 / 12.7-14.6 | 1.88 / 5.02 / 22-30 | 19 % / 61-64 % |
| 13.8 | 1.53 / 2.55 / 3.90 | 1.78 / 3.62 / 8.10 | 2.11 / 4.72 / 12.2 | 1.77 / 4.05 / 14.8 | 14 % / 52 % |
| 14.2 | 1.53 / 2.55 / 4.17 | 1.68 / 3.15 / 6.46 | 2.03 / 4.25 / 10.2 | 1.67 / 3.32 / 8.5 | 9 % / 36 % |
| 14.5 (ESH1 median 14.56) | 1.53 / 2.55 / 4.38 | 1.61 / 2.84 / 5.44 | 1.97 / 3.93 / 8.8 | 1.60 / 2.90 / 6.0 | 5 % / 20 % |
| 14.75-15.0 (X-COP) | 1.53 / 2.55 / 4.56-4.64 | 1.55 / 2.61 / 4.72-4.80 | 1.92 / 3.69 / 7.9-8.0 | = M1 | 1 % / 3 % |

**For groups the record misses most of the gas beyond R500, and for massive clusters almost none.**
- M1 at the group anchor holds 0.70 of the cosmic baryon share inside 3 R200c (gas plus 10 % stars). H25 finds about 1 at 2-3 virial radii, so M1 is if anything conservative there; CL reaches it.
- Gas is pushed out, not destroyed, at group scale.
- At the ESH1 clusters' mass, the measured outskirts (X-COP-anchored) add little inside R2, where the charge is set.

## Key table (R2 reading = the record's charge layout; canonical, h 0.672 / 0.686; alt identical to 4 decimals on every cluster key)
| key | record law, measured stars (SBC1) | **M1, measured stars** | M1, record f\* 0.034 | P24 variant | word (M1) |
|---|---|---|---|---|---|
| HSC H-Z L_out | +0.152 / +0.165 | **+0.141 / +0.153** (Z 5.1 / 5.5) | +0.229 (base +0.239) | +0.054 / +0.066 | STILL FAILS |
| HSC L_anc | +0.131 / +0.144 | +0.124 / +0.137 | +0.203 | +0.067 / +0.079 | STILL FAILS |
| HSC shape A | +0.018 | +0.014 | | -0.015 | PASSES |
| HSC H-A L_out (cross-check) | | +0.135 | | | STILL FAILS |
| LoCuSS L_S | -0.022 | -0.026 | +0.011 (base +0.016) | -0.106 | PASSES (P24: STRAINS) |
| CCCP | -0.022 | -0.028 | +0.010 | -0.108 | PASSES (P24: STRAINS) |
| CLASH | -0.041 | -0.045 | -0.016 | -0.110 | PASSES (P24: STRAINS) |
| XXL | -0.025 | -0.033 | +0.088 | -0.080 | PASSES |
| SPT x HST | -0.018 | -0.026 | | -0.138 | PASSES |
| eFEDS 2e14 | +0.282 +- 0.069 | +0.273 +- 0.072 | | +0.232 | STILL FAILS |
| eFEDS 5e13 | +0.405 +- 0.115 | +0.389 +- 0.126 | | +0.360 | NO VERDICT (no power) |
| KiDS row 20, median f\* 0.323 | +1.49 / +1.30 | +1.23 / +1.03 | +4.22 / +3.88 (base +4.41 / +4.07) | -1.19 / -1.30 | PASSES (as base) |
| **KiDS row 20 at tercile f\* 0.222** | +2.51 / +2.27 | **+2.27 / +2.02** | | -0.03 / -0.20 | STILL FAILS |
| KiDS G-MID-T3 | +0.41 / +0.85 | +0.29 / +0.73 | +2.11 / +2.47 | -0.72 / -0.25 | PASSES |
| KiDS G-OUT-Mall | +1.19 / +1.42 | +0.89 / +1.09 | +3.17 / +3.43 | -0.69 / -0.56 | PASSES |
| KiDS G-OUT-all | -0.72 | -0.90 | +0.71 | -1.95 | PASSES (P24 near the line) |
| other 10 KiDS keys | PASS | PASS | | PASS | PASSES |
| **X-COP mean / rms** (f\* 0.121) | -0.011 / 0.074 | **-0.015 / 0.075** | +0.008 (base +0.013) | **-0.084 / 0.112** | PASSES (P24: BREAKS) |
| groups Z | +1.62 | +1.62 (identical) | | +1.62 | PASSES |
| SPARC | | byte-identical in all 54 model jobs | | | PASSES |

**Lane word (R2, M1, measured stars): DOES NOT CLOSE.**
- HSC L_out moves 0.011-0.012 dex toward 0, against the 0.03 PARTLY line.
- Row 20 median moves 0.26 in Z, against the 1.0 line.
- No key newly passes and no key breaks.
- FRAGILE: P24 -> BREAKS X-COP; IMF x1.78 -> BREAKS KiDS G-OUT-all.
- CL, UP and DN give the same word (HSC moves 0.006-0.017 dex).

**Second reading (K2 charge at r_ta, M1, measured stars): BREAKS** X-COP (-0.074 / rms 0.102) and KiDS G-OUT-all (-4.07), G-OUT-T1 / T2 / T3, G-MID-T1 / T2, G-OUT-M2 and G-IN-Mall. LoCuSS / CCCP / CLASH STRAIN (-0.09 to -0.10) and XXL FAILS LOW (-0.19).
- On the other side, HSC L_out +0.005 / +0.015 (PASSES), L_anc passes, eFEDS 2e14 +0.071 and 5e13 +0.049 (both PASS), and row 20 at the tercile -1.40 / -1.54 (passes).
- Against K2S1 (K2 with the record gas), M1 moves HSC by -0.037 / -0.041 and row 20 by about -1. That overshoots: the K2 overshoot on gas-rich clusters and KiDS gets worse.
- The star brackets keep BREAKS and add SPT, LoCuSS and CCCP.

## Checks
| check | result |
|---|---|
| KA1 (mode off = record `_gc2_ext` on 62 ESH1 clusters; ESH1 base +0.2392) | max \|d\| 0, \|d\| 0. PASS |
| KA2 (SBC1 base at measured stars: H, LoCuSS, CCCP, CLASH, XXL, SPT, eFEDS 2e14; LoCuSS off vs record) | all \|d\| 0. PASS |
| KA3 (record grader off at 0.034 vs SBC1 BASE_0.034; X-COP +0.013) | max \|dZ\| 0, X-COP +0.0129. PASS |
| KA4 (model reproduces K26 G200 1.957, X-COP G(1.5) 1.547, P24 G200 2.194 / 1.964) | max \|d\| 1.5e-6 (A1 line 1e-3). PASS |
| KA4 reported | P24 at K26's mass: f500 0.038 against K26's 0.043, f200 0.063 against 0.058. Record's own G(1.5) 1.528 against X-COP 1.547; record G200 1.564 against K26 1.957. M1 group share at 3 R200c is 0.70 of f_b. |
| KA5 (groups Z and SPARC unchanged in every model job) | PASS (groups and SPARC do not read the cluster gas) |
| K2 hook with record gas = K2S1 | \|d\| 0 |
| MUTATE (gas change sign-flipped) | R2: model -0.011 / -0.012, mutant +0.011 / +0.012 in all 4 cells, **BITES**; row 20 -0.26 vs +0.25. K2: -0.037 / -0.041 vs +0.040 / +0.043, **BITES** |
| Hand estimate | HSC STILL FAILS: right (I said about +0.12; found +0.141, a smaller move than I guessed). Row 20 still fails: right (moved -0.24 at the tercile against my 0.5-1). X-COP moves < 0.01: right (0.005). No BREAKS / DOES NOT CLOSE: right. K2 BREAKS: right, but more keys than named. P24 possibly FRAGILE through X-COP: right. IMF x1.78 FRAGILE: not foreseen. |

## Limits
1. **Per-cluster outskirts are not measured.** M1 is a population model indexed by M500 from the record's own R500, which is catalogue / WL-calibrated. It cannot tell a gas-poor cluster from a gas-rich one at the same mass, and that is exactly the split the data show. No source here measures outskirts gas as a function of f_gas500 at fixed mass. A deficit-indexed closure ("missing gas relocated to r_cl") would need M500 x f_b and an NFW mass, i.e. LCDM's total mass per cluster, and would be circular. It was not graded.
2. **Anchors.** Only two anchors (K26 groups, X-COP clusters), with linear interpolation; ESH1's clusters sit between them (log M500 14.56). P24's cluster end disagrees with X-COP's own profiles (G200 1.96 against 1.55); the word depends on which is right (FRAGILE). Beyond R200 the slopes are extrapolated to r_ta (5-11 R500). CL's 1.70 slope exceeds closure at r_ta for groups (G 22-30), so it is unphysical there.
3. **Inside R500 unchanged.** K26's groups are flatter inside R500 too (beta 0.38). This moves gas within R500 for groups; not tested here.
4. **K26's halo masses and P24's optical proxy are calibrated differently** from the eRASS1 / KiDS catalogue masses. H25 / D26 give closure only qualitatively, projected and at z 0.5-0.8.
5. K2S1 and SBC1 limits carry over: one f\* per record job (interpolated), stars follow the record gas radially, X-COP is hydrostatic, ESH1 has diagonal errors and model n(z), CCCP / CLASH / XXL stars come from A22.

## Run (from this folder; one process at a time; downloads 2.6 MB in `_external_data/glc3/`)
```
python3 -I glc3_outskirts.py   # ~1 min -> glc3_outskirts.out / .json, glc3_anchors.json (anchors for P24 / CL; KA1-ext, KA4)
python3 -I glc3_record.py OFF_0.034 R2M1_<9 f*> K2M1_<9 f*> R2MUT_/K2MUT_{0.10,0.15,0.30,0.45} R2{P24,CL,UP,DN}_<7 f*>
                               # 55 jobs, 35-38 s each (~34 min), nice 19 -> cache_jobs/, record_run.log
                               # 9 f* = 0.034 0.0615 0.10 0.15 0.20 0.30 0.45 0.60 0.80; 7 f* = the first seven
python3 -I glc3_grade.py       # 269 s -> glc3_results.json, glc3.out (grade_run.log = console copy)
```
Read only:
- ESH1 `esh1_grade.py`, CAG2 `cag2_grade.py` and CAG5 `cag5_grade.py`, each exec'd up to its read-out.
- OCS1 `ocs1_formb.py`; CAG3 `cag3_kids.py` and `cag3_rules.py`.
- SBC1 `sbc1_stars.py` / `.json` and its BASE cache; K2S1's K2 cache and results.
- X-COP `fgas_profile.fits`.

The gas model lives in `glc3_gas.py` (frozen, sha256 in `FROZEN_SHA256.txt`).
