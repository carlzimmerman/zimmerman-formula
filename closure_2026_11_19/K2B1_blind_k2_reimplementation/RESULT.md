# K2B1: K2 (blind reimplementation) is NO VERDICT (cells disagree), FRAGILE. It trades the failures and does not close them. ESH1's HSC level gap falls from +0.24 to +0.10-0.12 dex but is still 3.6-4.4 sigma. The massive-cluster keys that the baseline passes now over-predict: LoCuSS and CCCP are 0.04-0.07 dex low at 2.3-5 sigma, the S1-S4 combined is -0.04 to -0.07 at 4.5-6.9 sigma, and X-COP sits on its 0.05 line (-0.047 / -0.053).

Criteria: `FROZEN_CRITERIA.md`, frozen before any graded number (sha256 and UTC time in `FROZEN_SHA256.txt`; re-checked OK after the runs). Amendments: `AMENDMENTS.md` (A1, post hoc, changes no word).
- The lane is blind to the other K2 lanes. It is not blind to ESH1's and CAG2's baseline results, which serve as its known answers.
- K2 is a candidate rule and is NOT ADOPTED. kappa = 1/2 and X are FITTED.
- Cold dark energy is a gravitating field component, never a particle. Not theory closed.
- Nothing is committed. The scorecard and `project_apeiron` are untouched.

## Verdict table
Ranges run over f* {0.034, 0.0615} x h {0.672, 0.686}. The canonical (a0 9.3603e-11) and alt (1.132e-10) footings are identical for both predictors (max difference 0), because neither cold function takes a0.

| key | baseline (record form B) | K2 | K2 word |
|---|---|---|---|
| ESH1 H-Z combined, level L_out (1.9-3.05 Mpc) | +0.225 to +0.252 +- 0.028, STILL FAILS | **+0.099 to +0.123 +- 0.028 (Z 3.6-4.4)** | **NO VERDICT (cells disagree)**: 3 cells "over 2, offset < 0.12", 1 cell STILL FAILS; FRAGILE (gas -0.04 -> STILL FAILS) |
| ESH1 H-Z combined, anchored shape A | +0.025 to +0.028 +- 0.034, PASSES | +0.009 to +0.012 +- 0.034 | PASSES |
| ESH1 by z bin, level | +0.29 / +0.17 / +0.19, all STILL FAILS | +0.14-0.16 STILL FAILS / +0.04-0.06 PASSES / +0.08-0.11 PASSES | mixed |
| ESH1 H-A (63 clusters, cross-check), level | +0.220 to +0.246, STILL FAILS | +0.094 to +0.118 | NO VERDICT (over 2, offset < 0.12) [FRAGILE] |
| CAG2 S1 LoCuSS (41), r500,WL | +0.005 to +0.029 +- 0.016, PASSES | **-0.069 to -0.046 +- 0.014 (Z -5.1 to -3.3)** | NO VERDICT (over 2, offset < 0.12) |
| CAG2 S2 CCCP (50), r500,WL | +0.004 to +0.029 +- 0.020, PASSES | -0.063 to -0.039 +- 0.017 (Z -3.6 to -2.3) | NO VERDICT (over 2, offset < 0.12) |
| CAG2 S3 CLASH (19), r2500,X | -0.021 to +0.002, PASSES | -0.070 to -0.048 +- 0.028 (Z -2.5 to -1.7) | NO VERDICT (cells disagree) [FRAGILE] |
| CAG2 S4 XXL (42), r500,MT | +0.082 to +0.108, NO VERDICT (cells) | -0.065 to -0.042 +- 0.045 | PASSES [FRAGILE] |
| CAG2 combined S1-S4 | +0.004 to +0.029 +- 0.011 | -0.067 to -0.044 +- 0.010 (Z -6.9 to -4.5) | (not a frozen word) |
| X-COP (record's key, 35 rows; line \|mean\| 0.05, rms 0.10) | +0.013 / +0.005, rms 0.075, PASSES | **-0.047 (PASSES) / -0.053 (FAILS LOW)**, rms 0.084 / 0.088 | NO VERDICT (cells disagree) |

**Overall (frozen rule):** ESH1's level is not STILL FAILS in every cell, and no key with power reaches FAILS LOW in every cell. So the word is **NO VERDICT (cells disagree), FRAGILE**.

**Plain reading:** K2 raises the cold dark energy inside 3 Mpc by about +0.07 dex for massive clusters and +0.10-0.14 dex for gas-poor ones. That is a nearly uniform lift, not one tied to gas fraction. It removes about half of ESH1's gap, but the same lift pushes the clusters that already fit past the data. LoCuSS, CCCP and the combined sample become significantly over-predicted, and X-COP lands on its line. The CAG2 trend (the gap tracks gas per lensing mass) is not what K2 changes.

## Implementation notes (frozen choices)
- **M_b,tot** is the record's Mbt: gas and stars inside the self-consistent r_ta, built with X73's `_gc2_ext` (beta 2/3, r_c 0.15 R500, slope 2.777 beyond R500, times (1 + f*)).
- **r_ta** is X30's `r_ta_com(Mbt) / (1 + z)` with X73's native replacements.
- **X** = NAT_RRAT = 5.27 and f_c = X / (1 + X). The target is the record's own pp["Mfair"] = X Mbt.
- **Zoom shape:** ZN3's `zn1_shape` on ZN4's table, the same table the record's chain reads.
- **R2** is the zoom halo's own 200c radius on the record's F3 background. M2 is solved from f_c M2 m(r_ta / R2) = X Mbt.
- **Cold mass:** f(r) = f_c M2 m(min(r, r_ta) / R2).
- **Beyond the zoom edge:** the profile would continue with the record's 8-point edge slope, but this was never needed (r_ta / R2 median 5.4-5.6, inside x_edge 6.3-7.8, in 0 of 4,000+ calls).
- **Root:** one per call (0 multiple roots).
- **Size of M2:** K2's M2 is 1.35-1.55 times the record's fair-share M200 (median; 16-84 % range 1.25-1.96).
- **Where the lift comes from:** the record's zn1_fn truncates the zoom profile at r_ta when the zoom edge lies beyond r_ta. Its cold mass at r_ta is then below X Mbt. K2 makes it equal X Mbt by construction.
- **Installation:** K2 replaces only `zn1_fn` inside OCS1's module namespace (`k2_core.install`). ESH1's and CAG2's grader texts run unchanged apart from that hook and the output paths (`k2b1_run.py`).
- **OTA1 bracket:** on K2, ESH1's OTA1-rule bracket is an identity whenever a fair-share R200 exists.

## Checks
| check | result |
|---|---|
| KA-E: baseline ESH1 H-Z combined L_out | +0.225 to +0.252, words SHAPE PASSES / LEVEL STILL FAILS: exact, PASS |
| KA-C: baseline CAG2 LoCuSS L_S | +0.005 to +0.029, S1-S4 words PASSES / PASSES / PASSES / NO VERDICT (cells): exact, PASS. CAG2's own KA2 in the baseline run: +0.146 vs +0.144, PASS |
| KA-X: baseline X-COP vs ZN4 stored mean / rms | max \|d\| 1.0e-4, PASS |
| ESH1's KA1, KA2 (LCDM machinery) | PASS (unchanged) |
| K-ID: K2 f(r_ta) = X Mbt | 1e-14 relative (`k2_unit.out`), PASS |
| K-FOOT: alt vs canonical | 0 for K2 and baseline (ESH1, CAG2, X-COP), PASS |
| **MUTATE** (charge placed at r_ta / 2) | ESH1 H-Z L_out (central cell) +0.110 -> +0.012 (moves 0.098 > 0.05); X-COP mean at f* 0.034 -0.047 -> -0.106 (moves 0.059 > 0.02): **BITES** |
| A1 (post hoc) | CAG2's KA2 prints FAIL under K2 because it compares against the stored baseline; it is a baseline-only check |

**Hand estimate against outcome.** I expected ESH1's level to fall to +0.14-0.17 and stay STILL FAILS. It fell further, to +0.10-0.12, which is why the cells split. I expected S1 / S2 near -0.055 at Z about -3, NO VERDICT: that held. I expected X-COP FAILS LOW: it sits on the line instead, so the cells disagree.

## Limits
1. K2 is implemented from one paragraph, and only the record's Mbt is graded as M_b,tot. A cosmic-fraction count of the patch's baryons would give a larger normalisation, lifting both ESH1 and the massive keys further.
2. ESH1's errors are diagonal, so its level Z is optimistic, as ESH1 states.
3. CAG2's S1 / S2 apertures couple the gas to the lensing noise (CAG2 limit 2).
4. X-COP is a hydrostatic key, not a lensing key.
5. Only the "fs"-mode chain with ZN4 shapes was run. The ZN4 seed spread was not propagated.
6. The record's other cluster keys (the 15 shear keys) were not graded here.

## Run (from this folder; no downloads; one process at a time, peak RSS 0.45 GB)
```
python3 k2_unit.py                        # ~5 s   synthetic clusters, model only -> k2_unit.out
python3 -I k2b1_xcop.py                   # ~1 s   X-COP baseline + K2, both footings -> xcop.out, xcop_results.json
python3 -I k2b1_xcop.py --mutate          #        -> xcop_MUTATE.out
python3 -I k2b1_run.py esh1 base          # ~20 s  -> base_esh1.out, base_esh1_results.json (KA-E)
python3 -I k2b1_run.py esh1 k2            # ~20 s  -> k2_esh1.out, k2_esh1_results.json
python3 -I k2b1_run.py esh1 k2_mut        # ~20 s  -> k2_mut_esh1.out (MUTATE)
python3 -I k2b1_run.py cag2 base          # ~35 s  -> base_cag2.out, base_cag2_results.json (KA-C)
python3 -I k2b1_run.py cag2 k2            # ~47 s  -> k2_cag2.out, k2_cag2_results.json
```
