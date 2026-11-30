# RKB1 RESULT: the checks RGK1 left unrun

These are the checks RGK1 did not run:

- (a) row 13's R_3 brackets on the alt footing;
- (b) ONE1's share brackets;
- (c) KO2's B1 and B2 brackets for row 12;
- (d) a neighbour kernel that passes row 13's frozen KA-N line.

Lane record:

- Criteria 945e52edbc (sha256 e13551073c...), committed alone before any script.
- AMENDMENTS A1 to A5. A4 is POST HOC.
- TEST lane. Adopts nothing, relabels nothing, changes no scorecard word. Rule 6 stays ADOPTED.
- Footings canonical and alt, never pooled. Kappa = 1/2 and 5.41 FITTED.
- Cold dark energy is a gravitating field component, never a particle.
- Nothing here says the data favour the framework or the standard model.

## The words

| item | canonical | alt |
|---|---|---|
| (a) row 13, R_3 at M_b -/+0.2 dex | not in scope; RGK1's frozen run on the coarse kernel gave PASS / PASS | **R_3 BRACKETS HOLD** (A1 kernel, KO2's line) |
| (b) row 13, shares 53.64 and 80 | **SHARE BRACKETS HOLD** (A1 kernel, KO2's line) | **SHARE BRACKETS HOLD** (A1 kernel, KO2's line) |
| (b) reported, X = 10.82 and 5.41 | FAIL / FAIL | FAIL / FAIL |
| (c) row 12, B1 (115 Mpc window) | late B1 HOLDS (LAYOUT CONSISTENT); early B1 HOLDS (LAYOUT MISSES, data above) | the same |
| (c) row 12, B2 (far band closed at zero) | **NO VERDICT** (frozen; see A4). POST HOC: late HOLDS (CONSISTENT), early HOLDS (MISSES, data above) | the same |
| (d) a kernel at the frozen KA-N line | **NO PASSING KERNEL IN THE LADDER**: no re-grade | the same |

- **Row 13.** On the A1 kernel the label stays **KiDS host-free: PASSES / PASSES**.
  - Both R_3 brackets on alt read PASS, and the two share brackets read PASS on both footings. So no bracket of this lane makes row 13 FRAGILE.
  - Alt stays FRAGILE through RGK1's k = 1 line (early types +2.14).
  - All of this is graded at KO2's kernel tolerance, as RGK1's A1 was, because no kernel in the ladder meets the stricter line frozen for this chain.
  - Row 13's frozen reading therefore remains RGK1's: NO VERDICT on canonical, NOT COMPLETED on alt.
- **Row 12.** Neither bracket changes a word.
  - Under B1 the predicted ratio of layout A rises to 0.27 / 0.28, and the data rise to 0.57.
  - Late types stay within 2 s_tot (d +1.66). Early types stay above (d +3.73 / +3.72).
  - B2's frozen reading is NO VERDICT, because I mis-specified one known answer (A4). Graded post hoc, it reads the same words as the primary design.
- **The kernel.** Bigger tables did not help; finer mass and redshift nodes cut the error 4.6 times but not enough (table below). The error is in interpolating the kernel between neighbour masses and redshifts, not in the table size.

## (d) the kernel ladder (KA-N, 300 configurations; frozen line 1e-3 |direct| + 1e-4 max|direct|)

| rung | canonical | alt |
|---|---|---|
| L0 = RGK1's 240 x 321 (twin T1) | 62 outside, max 6.01e-3 of max: FAIL | 54 outside, 3.91e-3: FAIL |
| A1 = 480 x 641 (RGK1's record) | 61 outside, 6.0e-3 | 51 outside, 3.9e-3 |
| L1 = 960 x 1281 | 60 outside, 6.00e-3: FAIL | 49 outside, 3.89e-3: FAIL |
| L2 = 1920 x 2561 | NOT BUILT (A3: about 10 h of CPU; L0 to L1 showed no change) | NOT BUILT |
| L3 = 960 x 1281, nodes 0.10 dex in log M and 0.1 in z | 6 outside, 1.31e-3: FAIL | stopped (A5: it cannot change the word) |

Every rung passes KO2's line (0 outside). The re-grade of (d) would have been POST HOC by construction; it is not printed.

## (a) and (b) in numbers (ONE1's gate at 1.6 R_h; z all / late / early, profile chi^2, type difference z)

| configuration | canonical | alt |
|---|---|---|
| A_c (layout A, PD1's share; equals RGK1's A1 exactly) | +0.210 / -1.128 / +0.670, 0.91, +1.26 PASS | +0.698 / -1.025 / +1.113, 1.36, +1.31 PASS |
| A_m (R_3 at M_b -0.2 dex) | RGK1 frozen run (coarse kernel): +0.451 / -1.044 / +0.887 PASS | +0.878 / -0.966 / +1.279, 1.64, +1.31 PASS |
| A_p (R_3 at M_b +0.2 dex) | RGK1 frozen run (coarse kernel): +0.015 / -1.209 / +0.484 PASS | +0.569 / -1.079 / +0.993, 1.20, +1.32 PASS |
| X = 53.64 | +0.478 / -1.079 / +0.913, 1.10, +1.29 PASS | +0.958 / -0.975 / +1.351, 1.79, +1.34 PASS |
| X = 80 | -0.503 / -1.231 / +0.021, 1.07, +1.14 PASS | -0.000 / -1.139 / +0.479, 0.85, +1.21 PASS |
| X = 10.82 (reported) | +4.05 / -0.27 / +4.19, 16.8 FAIL (G-K1 all, early; G-K2) | +4.28 / -0.22 / +4.40, 18.6 FAIL (same lines) |
| X = 5.41 (reported) | +4.85 / -0.09 / +4.93, 23.7 FAIL (same lines) | +4.93 / -0.07 / +5.00, 24.4 FAIL (same lines) |

- Against ONE1's counted-once halo at the same shares (ONE1 RESULT lines 62-66):
  - 53.64 reads the same (PASS / PASS).
  - **80 differs on canonical:** ONE1's halo FAILS (z all -2.69), while layout A PASSES (-0.50). Layout A ends the law at R_3, so a larger share lifts the model less.
  - 10.82 and 5.41 FAIL under both halos, by about +4 to +5 sigma in the all and early lines. Small shares leave too little outer signal.
- Every share layout passes KA-L1, KA-L2 and KA-L2X, the cold mass at r_ta equalling X_b to 7e-16.
- KA-N fails the frozen line at every share and passes KO2's line at every share. That is consistent with the ladder.

## (c) row 12 in numbers (KO2's chain, layout A_c; s_tot = sqrt(s_jk^2 + 0.05^2); d = (R_data - R_A) / s_tot)

| footing | type | design | R_data +- s_tot | R_A (noiseless) | d | word | with KO2's cross-shear as noise |
|---|---|---|---|---|---|---|---|
| canonical | late | primary (RGK1) | 0.277 +- 0.183 | 0.140 | +0.75 | CONSISTENT | - |
| canonical | late | B1 | 0.571 +- 0.179 | 0.273 | +1.66 | CONSISTENT, HOLDS | 0.639 +- 0.268 |
| canonical | late | B2 (post hoc) | 0.229 +- 0.154 | 0.105 | +0.81 | CONSISTENT, HOLDS | 0.113 +- 0.179 |
| canonical | early | primary (RGK1) | 0.487 +- 0.071 | 0.139 | +4.92 | MISSES (above) | - |
| canonical | early | B1 | 0.565 +- 0.076 | 0.281 | +3.73 | MISSES (above), HOLDS | 0.232 +- 0.165 |
| canonical | early | B2 (post hoc) | 0.393 +- 0.064 | 0.100 | +4.57 | MISSES (above), HOLDS | 0.166 +- 0.118 |
| alt | late | B1 | 0.571 +- 0.179 | 0.274 | +1.66 | CONSISTENT, HOLDS | 0.643 +- 0.271 |
| alt | late | B2 (post hoc) | 0.229 +- 0.154 | 0.104 | +0.81 | CONSISTENT, HOLDS | 0.112 +- 0.182 |
| alt | early | B1 | 0.565 +- 0.076 | 0.282 | +3.72 | MISSES (above), HOLDS | 0.233 +- 0.167 |
| alt | early | B2 (post hoc) | 0.393 +- 0.064 | 0.100 | +4.57 | MISSES (above), HOLDS | 0.167 +- 0.120 |

- No reading carries NOT SEPARATED FROM THE LAW (floor 0.9999).

## Checks

- **KA-W0** passes exactly: the copy reproduces every R and s of RGK1's `rgk1_ko2B_A_c.json` to 0.0; the primary noiseless values are 0.1402 / 0.1388 (canonical) and 0.1396 / 0.1387 (alt).
- **KA-X** passes: the 230 Mpc columns are byte-equal to RGK1's cache, and the pair counts are 12,818,695 / 6,405,419 / 13,123,491 per shuffle.
- **KA-B1d / KA-B2d** pass, to 4e-16. **KA-B4 under B1** passes.
- **KA-B4 under B2 FAILS (|R - 1| 0.24), because the check was mis-specified** (A4): the law with the neighbours' far band lies outside B2's design. Under the valid version (KA-B4', the plant without the far band) R = 1 is an identity of the least-squares solve. Hence B2's frozen NO VERDICT and the post hoc words.
- **Row 13 chain:**
  - ONE1's own known answers pass, 17 of 17 on each footing.
  - KA-O2 passes, to 4e-16 / 9e-16.
  - KA-O1 passes: |dR_s| 0.0003 / 0.0004, |dz| 0.006 / 0.002.
  - KA-A1 passes: alt A_c equals RGK1's A1 record to 0.0.
  - KA-L1 / KA-L2 / KA-L2X pass for all four share layouts.
- **Twins** all fail as required:
  - T1: RGK1's coarse kernel, 62 of 300 outside.
  - T2: B1 built from the 230 Mpc columns misses ko2.json's B1 by 0.294.
  - T3: share left at PD1's value, KA-L2X 1.1e-1.
- **Lean.** `RKB1.lean` compiles with exit 0 (`compile.txt`). It holds:
  - the word rule (all three cases, which cover every d);
  - s_tot >= 0.05;
  - the frozen KA-N line implying KO2's line;
  - the FRAGILE rule;
  - the eight row-12 bracket distances as rational inequalities.

  `RKB1_MUTATE.lean` (word rule loosened to 3, s_tot floor raised, the KA-N implication reversed, every distance given the wrong word) fails with 12 errors, exit 1 (`compile_MUTATE.txt`).

## POST HOC, kept apart

- B2's words (A4): the valid known answer was named after the B2 numbers were printed.
- A3 (skipping L2) and A5 (stopping L3 alt) were written after KA-N numbers, but before any graded number of row 13. They are numerical decisions, recorded as such.
- (d) is POST HOC by construction (CRITERIA section 1), but no re-grade exists.

## Priors against outcome

- **(d):** I gave 65 % that a rung passes. None did.
- **(a):** HOLD at 85 %. It held.
- **(b):**
  - 53.64 PASS on both footings, 75 %: it did.
  - 80 FAIL on canonical, 40 %: it passed.
  - 10.82 and 5.41 FAIL on both, 80 %: they did.
  - Share brackets HOLD: 55 % alt, 45 % canonical. Both held.
- **(c):**
  - Late B1 FLIPS, 55 %: it held, at d +1.66, because R_A also rose to 0.27.
  - Early B1 HOLDS, 90 %: it did.
  - B2: late HOLDS 80 %, early HOLDS 70 %. Both held, post hoc.

## Limits

- Row 13 is graded at KO2's kernel tolerance, as RGK1's A1 was, not at the stricter line frozen for its chain. The kernel's remaining error is in the node interpolation; at L3 it is 1.3e-3 of max.
- The canonical R_3 brackets are cited from RGK1's coarse-kernel run.
- Row 12's B1 keeps the plant's sky at the 230 Mpc window, as in RGK1. Only the instrument (design and columns) changes.
- Not done here (outside this lane): KO2's own KA-3b, and the no-power rows.

## Compute

- **KO2 neighbour pass:** 386 s.
- **Row 12 B1 / B2 run:** 1,115 s, peak 1.15 GB.
- **KA-N:**
  - L0: 175 s.
  - L1: 1,854 s, peak 4.3 GB.
  - L3 canonical: 3,853 s, peak 12 GB.
  - L3 alt: stopped after about 25 min.
- **Row 13 grades (A1 kernel):**
  - canonical: 963 s, plus 4 shares (2,856 s);
  - alt: 2,489 s, plus 4 shares (2,903 s);
  - peak 3.7 GB.
- **Share layouts:** 5 x 29 s.
- **Total:** about 5.6 h of CPU, at most two of this lane's processes at once, nice 19. Caches are in the scratchpad and not committed.

## Files

- **Lane papers:** CRITERIA.md, CRITERIA_SHA256.txt, AMENDMENTS.md, RESULT.md.
- **Row 12:**
  - `rkb1_ko2_pass.py` -> `rkb1_ko2_pass.*`;
  - `rkb1_ko2B.py` -> `rkb1_ko2B_A_c.*`;
  - `rkb1_grade12.py` -> `rkb1_grade12.*`.
- **Row 13:**
  - `rkb1_layout.py` -> `rkb1_layout_X*.*` (with the twin `_T3`);
  - `rkb1_one1.py` -> `rkb1_one1_{L0,L1,L3}_kan*.*`, `rkb1_one1_A1_*.*`;
  - `rkb1_words13.py` -> `rkb1_words13.*`.
- **Lean:** RKB1.lean, RKB1_MUTATE.lean, compile.txt, compile_MUTATE.txt.
- **Run logs:** `logs/*.txt`, with home paths replaced by placeholders.

Kappa = 1/2 and 5.41 FITTED. Rule 6 is a rule, not a solution of the action. Not a derived closure. Adopts nothing.
