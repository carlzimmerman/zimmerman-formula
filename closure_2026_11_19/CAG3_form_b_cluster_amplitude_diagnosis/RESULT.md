# CAG3: form B's cluster lensing level is the catalogue gas times X. NO PRINCIPLED CHANGE TRIED HERE CLOSES IT (K1-K5). The best, K2, halves the HSC gap and clears every KiDS key including row 20, but misses X-COP by 0.003 dex at f* 0.0615 (BREAKS X-COP, FRAGILE)

Criteria: `CANDIDATES_FROZEN.md`, frozen after the diagnosis and before any candidate ran. Hashes and time are in `FROZEN_SHA256.txt`, re-checked OK at the end. Amendments are in `AMENDMENTS.md`:
- A1: an indentation fix in the copied KiDS driver, before any KiDS number.
- A2: part 2 is a post hoc diagnostic.
- A3: a read-out bug. The budget check was applied to K1, against the frozen text.

The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed. Every candidate is NOT ADOPTED. Nothing here says the data favour the framework over LCDM. Row 20, the scorecard and `project_apeiron` are untouched. Nothing is committed.

## Verdict
1. **What sets the level.** At 0.5-1.4 Mpc, 87 % of form B's stacked Delta Sigma on ESH1's clusters is cold dark energy inside the fair-share R2 (67 % at 1.9-3 Mpc). That amount is X_nat M_b(< R2), with X_nat = 5.2715 (the native ratio the cluster path uses, not 5.41 or 5.364). So the level is the catalogue gas times X.
   - These clusters' catalogue f_gas500 is 0.079 (median; 0.089 for the 41 M3-range clusters). That is half the cosmic 1/(1 + X) = 0.159.
   - The 59.5 cap never binds: 60.5 M_b is 5-7 times LCDM's mass at every radius.
   - The law and any law boost are not on the cluster path. Form B there is Newtonian lensing of baryons plus the share (route E).
2. **No slip.** In the record's action, lensing equals the dynamical mass: slip is 3e-17 (AC9 T2) and 5.9e-15 with the Pi^6 blend (QX19 C2). The phi = psi static limit holds (QX17).
   - So the X-COP pass and the HSC fail cannot be split by a slip.
   - They split by gas fraction. X-COP's hydrostatic f_gas500 is 0.139. ESH1's clusters at X-COP masses (M500cat >= 3.5e14) have 0.096, which is 0.16 dex lower.
   - Per cluster, form B / LCDM-cat tracks the catalogue f_gas with correlation 0.99, largely by construction (A2). At X-COP's f_gas the offset would be +0.08 to +0.12 dex instead of -0.18.
   - XCV1's non-hydrostatic X-COP masses are lower, not higher, so they offer no relief.
3. **The budget exists, but it sits in the wrong place.** The patch charge (1 + X) M_b,tot is 1.03 (all) / 1.25 (M3-range) times LCDM's mass inside 3 Mpc. The record's layout puts the remainder between 3 Mpc and r_ta (median 7.4 Mpc).
4. **Candidates.** Moving that charge inward on the record's own collisionless zoom profile (K2) is the only change that gets near HSC without breaking KiDS. It lifts 0.13 dex, about half the gap. It sits 0.047 / 0.053 dex above X-COP's hydrostatic masses against the 0.05 line, so X-COP is the key that stops it.

## Diagnosis table (central cell: canonical, f* 0.034, h 0.672; per cluster in `cag3_diag.out`, 62 clusters, the 41 M3-range marked *)
| radius (Mpc) | form B / LCDM-cat M3D, all / M3 | baryons | cold dark energy < R2 | cold dark energy > R2 | law charge / layout (can / alt) | (M_b + law) / LCDM | 60.5 M_b / LCDM |
|---|---|---|---|---|---|---|---|
| 0.5 | 0.71 / 0.79 | 0.12 | 0.88 | 0.00 | 0.45 / 0.50 | 0.35 | 5.0 |
| 1.0 | 0.65 / 0.77 | 0.15 | 0.85 | 0.00 | 0.80 / 0.88 | 0.52 | 6.1 |
| 1.4 | 0.61 / 0.73 | 0.17 | 0.73 | 0.10 | 1.10 / 1.21 | 0.64 | 6.4 |
| 2.0 | 0.57 / 0.68 | 0.19 | 0.59 | 0.22 | 1.51 / 1.67 | 0.79 | 6.5 |
| 3.0 | 0.53 / 0.64 | 0.20 | 0.49 | 0.31 | 2.23 / 2.47 | 1.01 | 6.5 |

- Stacked Delta Sigma fractions: anchor = baryons 0.14, cold dark energy < R2 0.87, cold dark energy > R2 -0.01; outer = 0.18 / 0.67 / 0.15.
- LCDM-cat / form B is +0.205 dex in the anchor band and +0.257 dex in the outer band.
- Medians: R2 1.22 Mpc, R500 0.99, r_ta 7.4; M2 / M500cat 0.75; M_b,tot / M_b(R500) 4.2.

Which piece binds, per cluster: in all 62, the fair-share layout tied to the retained gas.
- The law overtakes the layout beyond about 1.2-1.4 Mpc in most clusters (column "law/layout" in `cag3_diag.out`). It is not used on the path.
- The 59.5 cap is never reached.
- The patch total (X M_b,tot) caps the layout only at r_ta.

## Candidates (frozen; both f*, both h, both footings; KiDS = the record's grader via SHP20's driver)
| id | rule | HSC H-Z L_out (4 cells, can) | HSC L_anc | HSC shape A | KiDS row 20 (G-OUT-M3) | KiDS MID | X-COP mean (f* 0.034 / 0.0615) | word canonical / alt |
|---|---|---|---|---|---|---|---|---|
| base | record | +0.225 to +0.252 | +0.20 to +0.22 | +0.03 PASSES | +4.41 / +4.07 FAILS | T3 +2.17 / +2.54 over | +0.013 / +0.005 | - |
| K1 X541 | X = 5.41 in place of 5.2715 | +0.214 to +0.241 | +0.19 to +0.21 | PASSES | +4.18 / +3.86 | T3 +2.02 / +2.39 | +0.005 / -0.003 | **STILL FAILS** / STILL FAILS (moves 0.011 dex) |
| K2 ZOOMTOT | charge counted on all patch baryons, laid on the record's zoom profile | +0.099 to +0.123 (Z 3.6-4.4) | +0.09 to +0.11 | +0.01 PASSES | **+1.51 / +1.33 passes** | all pass (T3 +0.08 / +0.54) | -0.047 / **-0.053** | **BREAKS X-COP@0.0615 [FRAGILE]**, both footings |
| K3 LAWUP | law until the patch is used, layout as floor | +0.10 to +0.14 | +0.20 to +0.23 (no lift) | -0.09 to -0.11 (Z -2.5 to -3.2) | +3.61 / +3.17 (alt +2.84) | T3 unchanged | unchanged | **NO VERDICT** (MUTATE does not bite; reads BREAKS HSC shape) [FRAGILE] |
| K4 GAL1 | galaxy branch on clusters: law, 59.5 cap on all patch baryons | +0.14 to +0.20 | +0.40 to +0.46 (worse) | -0.26 FAILS LOW | +4.76 | T2, b break; T3 +4.7 | +0.49 | **NO VERDICT** (MUTATE does not bite; reads BREAKS MID-T2, MID-b, OUT-b, X-COP, HSC shape) |
| K5 ZOOMLAW | K2 floor plus law, capped at the patch | +0.057 to +0.093 (Z 2.0-3.4) | +0.09 to +0.11 | -0.02 / -0.04 PASSES | +1.70 / +1.44 (alt +1.34) passes | all pass | -0.047 / -0.053 | **BREAKS G-OUT-all@0.0615 (Z -1.99 / -2.02; alt also @0.034), X-COP@0.0615 [FRAGILE]** |

- No candidate CLOSES. None changes SPARC: the grader output is byte-identical to the base in every job.
- Groups stay at Z +1.62. Rows 35 / 37 (dwarfs) sit on the galaxy path, which the hook never touches.
- K2 and K5 move in G-MID-T3, G-OUT-Mall and G-OUT-M3 (row 20) on KiDS.
- FRAGILE comes from ESH1's gas x 10^{+-0.04} bracket and the H-A cross-check. For K5 the gas bracket would turn the HSC level word to PASSES.
- K2's X-COP miss is 0.003 dex over the line at f* 0.0615. At f* 0.034 X-COP passes (-0.047).

## Reading
- **The ESH1 deficit is a gas-fraction statement inside form B.** Form B sets the lensing mass to (1 + X) times the retained gas. eRASS1's lensing-calibrated masses imply f_gas well below X-COP's hydrostatic f_gas at the same mass.
  - With no slip, the two cannot both be met by a theory that ties the cold dark energy to the retained gas.
  - GS4 found eRASS1's gas masses agree with pointed X-ray (+0.005 dex). So the split is in the total mass scale (lensing-calibrated vs hydrostatic), not in the gas.
- **K2 is the one principled rule that moves the right way everywhere except X-COP.** Its principle: the charge is collisionless and stays with the collisionless profile when gas leaves (rule 5 / Bullet).
  - It lifts HSC by 0.13 dex, about half the gap. It clears row 20 and the whole KiDS set.
  - It overshoots X-COP's hydrostatic masses by about 0.05 dex.
  - If X-COP's hydrostatic masses are biased low by the usual 10-20 %, that overshoot is in the right direction. That is a reading, not a grade: XCV1's non-hydrostatic masses do not support it.
  - K2 still leaves HSC at +0.10 to +0.12 (Z 3.6-4.4).
- **The rest.**
  - The law on clusters (K3, K4) lifts the outskirts but not the anchor, and turns the profile shape wrong.
  - X = 5.41 is a 0.011 dex effect. The grid ratio 5.364 lies between it and the native ratio, so it moves less.
  - Any route that lifts the anchor band has to bring charge inside R2 that the retained gas does not source.

## Checks
| check | result |
|---|---|
| KA1: HSC base reproduces ESH1 (H-Z combined L_out, four cells) | max diff 0 (PASS) |
| KA2: KiDS base reproduces SHP20 / ZN4 (G-OUT-M3 +4.41 / +4.07, +4.13 / +3.81; X-COP +0.013 / +0.005) | PASS |
| KA3: hook mode "off" vs the unhooked predictor | max diff 0 (PASS) |
| footings | base and K1 / K2 identical on both footings (the cluster path takes no a0); K3-K5 differ and are graded separately |
| MUTATE (change sign-flipped), HSC L_out | K1 BITES (-0.011 / +0.012); K2 BITES (-0.129 / +0.180); K5 BITES (-0.159 / +0.184); K3 and K4 DO NOT BITE (the floor at the record layout absorbs the flip) |
| MUTATE on KiDS G-OUT-M3 (reported) | K2: -2.90 / +2.91; K5: -2.71 / +2.89 |
| budget (K3-K5) | cold dark energy at r_ta = X M_b,tot exactly (K3, K5); K4 at or below 59.5 M_b,tot; K2 is normalised to it by construction; no K2 cluster has r_ta beyond the zoom edge (0 of 1318) |

## Limits
1. LCDM-cat is the stand-in for "what HSC asks" in the per-cluster diagnosis. The graded HSC numbers use the data stacks themselves.
2. The f_gas correlation in part 2 is mostly built in (A2). The physical content is the X-COP vs eRASS1 f_gas gap at matched mass.
3. X-COP is graded on hydrostatic masses, as the record does. No lensing mass for X-COP is on disk.
4. K2's zoom profile uses the ZN3 / ZN4 shapes at ng 80, interpolated in mass as the record does. Its normalisation at r_ta uses the zoom's own M(< r_ta) / M200.
5. ESH1's limits carry over: diagonal errors, model n(z), no miscentring.
6. Groups do not move under any candidate in this grader (Z +1.62 throughout). That key is not sensitive to the cluster-path cold function here.

## Run (from this folder; nothing downloaded; one process at a time; peak memory not measured)
```
python3 -I cag3_diag.py     # ~10 s  -> cag3_diag.out / .json  (per-cluster diagnosis)
python3 -I cag3_hsc.py      # 146 s  -> cag3_hsc.out / .json   (HSC key, all candidates, mutants, KA1, KA3)
python3 -I cag3_kids.py BASE_0.034 BASE_0.0615 K2_0.034 K2_0.0615 K5_0.034 K5_0.0615 K1_0.034 K1_0.0615 K3_0.034 K3_0.0615 K4_0.034 K4_0.0615 K2MUT_0.034 K5MUT_0.034 K1MUT_0.034 K3MUT_0.034 K4MUT_0.034   # 10 min 34 s -> cache_jobs/
python3 -I cag3_xcop.py     # <1 s   -> cag3_xcop.out / .json  (X-COP vs ESH1 gas fractions)
python3 -I cag3_read.py     # <1 s   -> cag3.out / cag3_results.json (words)
```
Other lanes' files (ESH1, OCS1, SHP20, rebuild_2026_10_22, X-COP data) are read only.
