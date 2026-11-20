# XGP1: XXL's gas-rich half (+0.02) vs eRASS1 x HSC (+0.21): RECONCILED [FRAGILE]. The difference is in the data's gas per lensing mass, not in form B, and three supported causes bring it to +0.045 +- 0.086 dex.

**Word (frozen lines): RECONCILED [FRAGILE].**
- **The raw difference.** D_hi = L_eRASS1 - L_XXL,hi = **+0.190 +- 0.067 dex (Z +2.8)**. It is identical in all four f* x h cells and on both footings (+0.190 to +0.191).
- **Joint correction.** One joint run applies every counted cause: eRASS1 gas x 1.091, the X-ray aperture on both sides, poor-fit clusters restored, XXL class C1 only, XXL matched to eRASS1 in gas mass and z, and one common stellar prescription. It removes **+0.145 dex (76 %)**. The residual is **R = +0.045 +- 0.086 (Z +0.5)**, the same in every cell.
- **FRAGILE.** Two bracket ends each turn the word to PARTLY:
  - with no eRASS1 gas recalibration (k 1.00), R is +0.088;
  - the lensing-pipeline bracket at -0.035.
- **Where the gap sits.** Almost all of D_hi is in the data term: log of sum M_lens over sum M_gas at the aperture differs by **+0.207**. Form B's own multiplier (sum M_pred / sum M_gas) differs by only -0.017.
  - At similar gas mass (medians 2.0e13 and 2.5e13 M_sun), eRASS1 clusters carry about 2.7 times the lensing mass of XXL's gas-rich half (medians 3.15e14 and 1.16e14).
  - XXL's gas-rich half also sits at higher z (0.43 against 0.30).
  - Any predictor proportional to baryons sees the same difference.

The lane is not blind (CAG2 / ESH1 / CAG1 / CAG4 known). kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Nothing here says the data favour the framework over LCDM. The scorecard and `project_apeiron` are untouched. Nothing is committed.

Criteria: `FROZEN_CRITERIA.md`, frozen before any cause was computed. The sha256 and UTC time are in `FROZEN_SHA256.txt`, and the hash re-checked OK at the end.

Amendments (`AMENDMENTS.md`):
- **A1 (POST HOC, after the first full run).** Three code faults were fixed:
  - an a3 unit slip of 1 dex;
  - c2 placed Umetsu's M500,MT at Eckert's radius;
  - the matched-sample bootstrap omitted XXL's own sampling.

  The first run is kept as `xgp1_run0_before_A1.out`. It gave the same word: R +0.045, sigma_R 0.065, RECONCILED [FRAGILE, same two flips]. Its D_scal was -0.119; that number came from the wrong-mass c2.
- **A2 and A3.** Descriptive or reported only.

## Cause table (Delta = dex of D_hi removed; computed one at a time from the base; canonical, f* 0.034, h 0.672; canonical = alt)
| id | cause | result | Delta | counted |
|---|---|---|---|---|
| a1 | same clusters in both samples | XXL-N lies at l 170.5, b -59.4, in the eROSITA-RU half. One eRASS1 primary source is in the box, with 0 matches among 136 XXL clusters | NOT EVALUABLE (0) | yes (0) |
| a2 | eRASS1 MGAS500 vs deep pointed gas, same clusters (record's ACCEPT + X-COP set, x 1.091) | L_E +0.206 -> +0.166 | **+0.040** [+0.000 at k 1.00 (CAG2 D1 bright clusters), +0.096 at 1.236 (X-COP)] | yes |
| a3 | M_gas at fixed T, eRASS1 minus XXL fit (descriptive) | +0.37 dex (eRASS1 gas HIGHER). The well-measured-KT eRASS1 clusters sit at z 0.09; eROSITA vs XMM T calibration, selection and evolution are not separable | not counted | no |
| b1 | aperture: eRASS1 at its X-ray R500,cat (XXL's convention), NFW(M200WL, c200WL) | L_E +0.173 | **+0.033** | yes |
| b2 | aperture: XXL,hi at r500 from its own HSC M500 | L_X,hi +0.082 (reported) | +0.066 | no |
| c1 | stack vs per cluster (eRASS1) | ESH1 stack +0.239 (re-run) minus per cluster +0.206 | +0.033 (raises D_stack to +0.223) | no |
| c2 | XXL per-cluster lensing noise / prior: Umetsu's noise-free WL-calibrated M500,MT at its own r500 | L_X,hi +0.082 +- 0.026 (n 20) | +0.066 | no |
| c2E | scaling-relation pair: eRASS1 catalogue M500 at R500,cat vs c2 | L_E +0.167 +- 0.018. **D_scal +0.085 +- 0.032 (Z +2.7)**, +0.045 after a2: RECONCILED | | own line |
| c2x | extra: Eckert's M500,MT (a median 1.87 times Umetsu's) at r500,MT | L_X,hi +0.286, L_X (all) +0.362 | | no |
| c3 | XXL,hi S/N >= 2 (selects on lensing noise) / posterior medians | +0.152 (n 8) / +0.028 | bracket | no |
| c4 | inverse-variance mean of L_i, XXL,hi | +0.137 (n 9). Not computable for eRASS1: no per-cluster mass errors on file | | no |
| d1 | XXL class C1 only | L_X,hi -0.006 (n 20) | **-0.022** | yes |
| d2 | eRASS1 with Okabe's poor-fit clusters restored (8 with gas and mass) | L_E +0.197 (n 70) | **+0.009** | yes |
| d3 | eRASS1 richness halves (lambda 47) | rich +0.162 / poor +0.318 | | no |
| e1 | z and gas-mass distributions: XXL (all 42) matched to each eRASS1 cluster, 3 nearest in (log M_gas, z) | L_X,matched +0.112 +- 0.064 | **+0.095** | yes |
| e2 | reverse: eRASS1 restricted to XXL,hi's 5-95 % gas and z range | L_E +0.321 (n 29) | -0.115 (reported) | no |
| f1 | stellar term in the chain | same f* cells both sides | 0 by construction | yes (0) |
| f2 | one stellar prescription for both (Kravtsov 2018 M*(M500) at the X-ray M500) | E +0.151 (median f* 0.204); XXL,hi -0.069 (f* 0.241, using Eckert's inflated M500) | **-0.030**. A3 variant at Umetsu's M500: +0.001 | yes |
| g | statistics | D_hi Z +2.8; D_all +0.110 +- 0.055 (Z +2.0); D_scal Z +2.7 | gate | |
| h | lensing pipeline (HSC S16A / Umetsu 2020 vs S19A / Okabe 2025) | not computable here | +-0.035 bracket | in sigma |
| **sum of single Deltas** | | | **+0.125** | |
| **joint run** | E: gas x 1.091, R500,cat, + poor-fit, K18 stars. X: C1 pool matched to E, K18 stars | E +0.069 +- 0.025; X +0.024 +- 0.058 | **+0.145 (76 %)** | |
| **residual R** | | **+0.045 +- 0.086** (stat 0.064; a2 half range 0.047; h 0.035) | | |

Secondary lines (same rules):
- **D_all** (all 42 XXL): raw +0.110 (Z +2.0). It shares the joint residual, so RECONCILED.
- **D_stack** (ESH1's stack): raw +0.223. Residual +0.078 once the stack-over-per-cluster offset is added, so PARTLY.
- **D_scal** (scaling-relation masses on both sides): RECONCILED.

## Reading
- **The puzzle's premise was "similar gas masses", but the gas masses are not the comparison that matters.** Form B turns gas into total mass with nearly the same factor on both samples: 10^0.86 to 10^0.88 at the aperture. What differs is how much lensing mass sits on that gas.
  - XXL's gas-rich half is the gas-richest subset of a low-mass X-ray sample: gas per lensing mass 0.132 at r500,MT, at z 0.43.
  - eRASS1's clusters hold 0.082 at r500,WL, at z 0.30.
- **The causes, in order of size:**
  1. **Redshift and mass mix (+0.095).** XXL's own low-z clusters read high: CAG2's z-halves were -0.004 and +0.236. Matched to eRASS1's (gas, z), XXL reads +0.11, not +0.02.
  2. **eRASS1 gas calibration against deep pointed X-ray (+0.04, range 0 to +0.10).**
  3. **Aperture (+0.033).** Reading eRASS1 at its X-ray R500 as XXL is read.

  Selection (C1 class, poor-fit) and stars are small and partly cancel.
- **XXL's per-cluster HSC masses are low S/N.** Replacing them by Umetsu's noise-free WL-calibrated M500,MT raises XXL,hi to +0.08. On that scaling-relation footing the gap is +0.085, then +0.045 after a2. Either way the two samples meet at about +0.02 to +0.08 once like is compared with like.
- **Not a resolution of the cluster level.** After the joint corrections both samples still sit above form B: eRASS1 at +0.069 per cluster and XXL matched at +0.024. eRASS1 low-richness clusters read +0.32 against +0.16 for rich ones (d3), the same direction as XXL's low-gas half.
  - The remaining question is the one CAG2 posed: form B's cold share follows retained baryons, so it inherits gas depletion.
  - This lane shows that the XXL-vs-eRASS1 contrast adds no separate anomaly on top of that.
- **Eckert 2016's M500,MT is 1.87 times Umetsu 2020's bias-corrected M500,MT.** XXL's gas aperture r500,MT is therefore about 23 % wider than the HSC-calibrated r500. Read against Eckert's own masses, XXL would sit at +0.29 to +0.36 (c2x). XXL's "agreement" with form B depends on which mass scale is used.

## Checks
| check | result |
|---|---|
| KA1: CAG2 XXL S4, four cells and halves | +0.082 to +0.108, max diff 0.0000; halves +0.016 / +0.349: PASS |
| KA2: CAG2 A4 eRASS1 per cluster | +0.2061 vs +0.2061: PASS |
| KA3: ESH1 stack re-run in-process (read-only exec) | H-Z combined central +0.2392 vs stored +0.239 (cells +0.225 to +0.252): PASS |
| KA4: footings | alt = canonical, max diff 0 (canonical a0 9.3603e-11, alt 1.132e-10; the cluster "fs" path does not use a0): PASS |
| KA5: f1 identity | same function and cells: PASS |
| MUTATE: XXL (M_gas, r500,MT) permuted (seed 7) | L_X,hi +0.016 -> -0.150 (moves -0.166); e1 Delta +0.095 -> -0.025 (moves -0.120): **BITES** |
| frozen hash | re-checked OK |

Hand estimate against the result:

| cause | estimated | found |
|---|---|---|
| a1 | NOT EVALUABLE | NOT EVALUABLE |
| a2 | +0.04 | +0.040 |
| b1 | +-0.03 | +0.033 |
| c1 | +0.03 | +0.033 |
| e1 | +0.05 to +0.10 | +0.095 |
| D_hi | +0.19 +- 0.07 | +0.190 +- 0.067 |
| data term | 0.13 | +0.207 |
| d2 | -0.01 | +0.009 |
| f2 | +0.03 | -0.030 (wrong sign, driven by Eckert's inflated M500; +0.001 with Umetsu's) |

The expected word was PARTLY. The found word is RECONCILED [FRAGILE], with PARTLY at two bracket ends.

## Limits
1. **No same-cluster comparison of the two gas methods (a1).** XXL-N is outside eROSITA-DE. a2 rests on the record's small same-cluster set of massive clusters; its range sets the FRAGILE flag. a3 (fixed T) points the other way and is not interpretable.
2. **Small XXL sample.** XXL,hi has 21 clusters, many with HSC S/N below 2. e1 reuses the 42 XXL clusters about 4.4 times each; the two-level bootstrap (A1.3) carries this.
3. **No per-cluster errors for eRASS1.** Okabe's per-cluster masses carry no errors in the extracted table: c4 is XXL only, and the eRASS1 bootstrap is over clusters only.
4. **Lensing pipelines (h) are not compared directly.** HSC S16A with Umetsu's priors against S19A with Okabe's NFW fits; this enters only as the +-0.035 bracket.
5. **Two different X-ray radii in the joint run.** The joint run reads eRASS1 at R500,cat and XXL at Eckert's r500,MT. Both are X-ray radii, but on different mass scales; the Eckert scale is 1.87 times the HSC-calibrated one.
6. **Stars.** K18 stars are tied to hydrostatic / Y_X M500. A3 shows f2 moves from -0.030 to +0.001 depending on the XXL mass scale.
7. **Diagonal errors throughout.** The LSS covariance enters only the stack (c1), which is not in the joint sum.

## Run (from this folder; no new download: inputs from CAG2, ESH1 and the record's eRASS1 catalogue)
```
python3 -I xgp1.py            # 19.5 s, one process -> xgp1_results.json, xgp1.out (includes the ESH1 re-run, read-only)
python3 -I xgp1.py --mutate   # 1.0 s  -> xgp1_results_MUTATE.json, xgp1_MUTATE.out
python3 -I xgp1_a3.py         # A3 (post hoc, reported only) -> xgp1_a3.out
```
Reused read-only:
- `../CAG2_per_cluster_lensing_amplitude/cag2_samples.json`, `cag2_results.json` and `cag2_d3.json`;
- `../ESH1_erass1_independent_shear_outer/esh1_clusters.json` and `esh1_grade.py`;
- `../OCS1_independent_outer_cluster_shear/ocs1_formb.py`;
- `../../_external_data/cag2/hscxxl_table2.tsv`;
- `../../real_research/data/erass1cl_primary_v3.2.fits`.

Sources:
- Umetsu et al. 2020 (VizieR J/ApJ/890/148);
- Eckert et al. 2016 (arXiv 1512.03814);
- Okabe et al. 2025 (arXiv 2503.09952);
- Kravtsov et al. 2018 (via CAG1).
