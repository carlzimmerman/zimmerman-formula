# VG13 RESULT: the claimed G13a flip does not hold (2026-12-10)

Spec: `FROZEN_CRITERIA.md` (committed alone first: `a9002b0f98`). Departures D1-D5 in `DEPARTURES.md`, each written
before the run that used it. Carl's decision (2026-12-10): check DeepSeek's work for clues and keep going.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold
dark energy is a gravitating field component. No network. Run: 76 s, peak RSS 0.58 GB, one thread.

## Verdict

1. **FLOOR ARTIFACT CONFIRMED, but only in the (e2) counterfactual path.** The record's `at_bins` does floor negative
   DeltaSigma (`log(max(ds, 1e-30))`). For the (e2) shells it matters: every one of the 109 M3 clusters has negative
   DeltaSigma at the graded radii. The deficit shell [0.3, 1] r_ta is negative at all eight bins, and the lobe is
   negative inside 0.1 r_ta. The floor under-reads the (e2) outer response by 2.42 % / 2.53 % and raises Z_out by
   +0.057 / +0.052, which works **against** the (e2).
   **It does not touch the record's own G13a word.** At A = 0 the floor moves the S1 template's OUTER band sum by
   -2.3e-4 and its INNER sum by +2.0e-4 / +1.0e-4. That is at most about 0.002 in Z, so +4.41 / +4.07 stand.
   The data are not floored. 207 of 643 and 202 of 644 measured outer-band bins are negative, and they enter the
   linear band amplitude sum(W D) / sum(W P) with their sign.
2. **G13a DOES NOT PASS with (e2) at the claimed A.** I computed the like-for-like signed route with my own analytic
   shells, my own miscentring and DeltaSigma read exactly at the bins. It reads **Z_out +2.009 canonical (FAILS) /
   +1.962 alt (inside by 0.038)**. The alt footing is **FRAGILE** on its own terms: margin < 0.1, infeasible under
   JLS1's frozen cold budget, and a shape off JLS1's frozen grid.
3. **G13A_CONV's deciding "exact shell" row (+1.812 / +1.802) is an algebra error.** In its `shell_dsig`, for
   r1 < R <= r2 the cumulative projected mass is `C/3 (r2^3 - (r2^2 - R^2)^1.5)`. It omits `- C/3 r1^3`, the hollow
   centre. A replica of that formula reproduces +1.8124 / +1.8017 (K1b, |d| 4e-5). The correct analytic shell reads
   **+2.005 / +1.950**, which agrees with my numerical projection: K2 holds to 1.6e-5 on a planted signed shell.
   The 0.19 "margin" in LANDING section 1 comes from this bug, not from the floor.
4. **A = 0.39 / 0.35 is not feasible under JLS1's frozen rule.** That rule is S1's cold density plus the mean cold
   density 5.41 rho_b(z), giving A_max **0.175**. Under it the claimed A is infeasible by 2.2x / 2.0x, and 109 of 109
   clusters fall short. It becomes feasible only if the stored profile is continued with an **r^-2** tail
   (A_max 0.640 / 0.632). Two alternatives use the record's own outer slopes:
   - the stored profile's own r^-3 slope gives A_max 0.375: canonical is infeasible (57 / 109 clusters short) and
     alt is feasible;
   - the record's uncut `baryons_record` profile (GC2 slope 2.78, the profile that defines M_b and r_ta) gives
     A_max 0.320: infeasible on both footings.
   The r^-2 tail is shallower than both of the record's own tails. It is a choice made after the stored reading
   failed, not the profile's own continuation.
5. **A is a fitted constant, and so is the shape.** A = 0.39 / 0.35 is MULTICOMB's |Z| = 2 crossing on the floored
   route (0.395 / 0.348, rounded down). The shape (0.1, 0.3, 1.0) was picked from a searched list as "the one that
   closes", and its xc / x2 = 3.33 is not on JLS1's frozen key-T grid (xc / x2 in {1.5, 2, 3}). The feasibility
   continuation was chosen after the stored reading failed. That makes **six tuned numbers or choices** (A twice,
   x1, x2, xc, the tail) behind a sub-0.05 margin on one footing and a fail on the other.
   Look-elsewhere: on JLS1's 66 frozen key-T shapes, **0 / 66 close G13a inside the frozen feasibility on either
   footing**, and 2 / 66 close only with the r^-2 tail.
6. **No decision adopts the flip.** LANDING's "adoption" and its 11/4/2 card are claims. No CARLS_DECISION or
   OWNER_DECISION file adopts them. The latest dated tally (Carl's decision 2026-12-10, 5.41 read as free) is form B
   **10 PASSES / 4 FAILS (G2, G10c, G11a, G13a) / 2 NOT DECIDED / 1 NO-GO (G0b)**. Nothing here changes it.

## 1. The routes on G-OUT-M3 (A = 0.390 canonical / 0.350 alt)

| route | footing | outer rel (A = 1) | mid rel | Z_out at A | A at \|Z\| = 2 | word |
|---|---|---|---|---|---|---|
| **own_mis (deciding: own shells, own miscentring, exact at RC)** | canonical | +0.696783 | -0.081354 | **+2.008716** | 0.3914 | **FAILS** |
| **own_mis** | alt | +0.719179 | -0.079295 | **+1.962479** | 0.3438 | inside (FRAGILE) |
| own_exact (analytic, no miscentring; information) | canonical | +0.697958 | -0.083702 | +2.004670 | 0.3908 | FAILS |
| own_exact | alt | +0.723459 | -0.080691 | +1.949916 | 0.3417 | inside |
| record kernels, signed interpolation | canonical | +0.704322 | -0.080423 | +1.982757 | 0.3872 | inside |
| record kernels, signed interpolation | alt | +0.725027 | -0.077925 | +1.945312 | 0.3410 | inside |
| record kernels, floored (`at_bins`) | canonical | +0.687687 | +0.003441 | +2.040040 | 0.3966 | FAILS |
| record kernels, floored | alt | +0.707160 | +0.004497 | +1.997760 | 0.3496 | inside |
| G13A_CONV "exact" (bug replica, K1b) | canonical / alt | - | - | +1.812398 / +1.801678 | - | (bug) |

The record kernels' signed route sits about 0.026 / 0.017 below my exact projection. The planted shell (K2) shows
the kernels' log-interpolated projection is off by 0.4 % against the analytic truth, while mine is off by 1.6e-5.
At a margin this small, that numerical difference decides the canonical word, which is why the deciding route is
the one checked against the analytic shell.

## 2. The floor, measured

| item | canonical | alt |
|---|---|---|
| M3 clusters with negative DS at the bins: lobe / deficit / U | 109 / 109 / 109 | 109 / 109 / 109 |
| floor bias at A_dec: Z_floor - Z_signed | **+0.057283** | **+0.052448** |
| outer response, signed / floored - 1 | +2.42 % | +2.53 % |
| S1 at A = 0: clusters with DS < 0 anywhere on RF | 17 / 109 (only at R <= 0.26 Mpc; miscentring, d up to 0.35 Mpc) | 14 / 109 |
| S1 at A = 0: OUTER / MID / INNER band sum, floored / signed - 1 | -2.3e-4 / -9.0e-5 / +2.0e-4 | -2.3e-4 / -9.3e-5 / +9.9e-5 |
| NFW c 4 (positive mass): negative DS only at R <= 0.36 Mpc (miscentring); bins 3-7 floored vs signed | 1.2e-3 | 1.2e-3 |
| data: negative measured outer bins; floor on data | 207 / 643; none | 202 / 644; none |

The floor reaches positive-mass profiles too, through miscentring: a miscentred Sigma rises inside the offset, so
DeltaSigma < 0 there. At the graded bins the effect is at most 2.3e-4 of a band sum, so no record word moves.

## 3. Feasibility (min over 109 M3 clusters; deficit shell [0.3, 1] r_ta)

| continuation of the baryon profile | + mean at cluster z (JLS1's rho_b(z)) | + mean at z = 0 | no mean |
|---|---|---|---|
| **C0 stored S1, cut at 3 Mpc (JLS1's frozen rule)** | **0.1753** | 0.0522 | 0.0000 |
| C1 stored shape, own r^-3 slope, no cut | 0.3745 / 0.3742 | 0.2660 / 0.2656 | 0.1992 / 0.1989 |
| C2 record uncut `baryons_record` (GC2 2.78) | 0.3205 / 0.3204 | 0.2033 / 0.2031 | 0.1452 / 0.1451 |
| C3 r^-2 tail (G13A_CONV's choice) | 0.6403 / 0.6318 | 0.5172 / 0.5087 | 0.4650 / 0.4564 |

A = 0.390 / 0.350 is feasible under C3 on both footings and under C1-at-z on alt only. The C3 z = 0 row reproduces
G13A_CONV's 0.524 / 0.515 to 1 %. The S1 cut is at r = 3 **Mpc** (the code compares `RG` in Mpc with
`rcut = 3.0`), not at 3 R500 as G13A_CONV states.

## 4. Side effects at A_dec

| key / gate | canonical | alt | note |
|---|---|---|---|
| G-OUT-Mall (own code, all 326 clusters) | +3.357 -> **+1.178** | +3.643 -> **+1.613** | the (e2) helps this key |
| G-OUT-M1 / M2 | +0.41 / +0.23 | +0.63 / +0.59 | pass |
| G-MID-T3 (PROXY: M3 mid response on the T3 cell) | +2.170 -> **+2.367** | +2.536 -> **+2.700** | still FAILS and moves away (signed mid response -0.08) |
| G-OUT-all (PROXY: Mall outer response) | +0.825 -> -0.701 | +0.808 -> -0.558 | pass |
| G11a (READ: G11R2 g11r2.json, sha256 in vg13.json; not re-run) | G1M +6.71 sigma, G3M +6.33 | G1M +6.68, G3M +6.33 | FAILS either way |
| G14 / CMB (READ: G13A_CONV) | dA -0.033 (-1.43 sigma) | -0.029 (-1.25) | passes; own per-cluster Fourier mass shift at k = 0.05/Mpc median +4.6e-3 / +4.0e-3 |
| G10a (JLS1's F5 rule) | NOT GRADED | NOT GRADED | the lobe's inner edge 0.1 r_ta is 9-88 kpc for log M_b 8-11, inside 100 kpc |

So even where G-OUT-M3 is inside the line (alt), ZN4's 15-key class still has G-MID-T3 failing, and the (e2) makes
it worse. The T3 sample is not rebuilt here, so that row is a proxy.

## 5. Fit count and look-elsewhere

| choice | value | how it was set |
|---|---|---|
| A canonical | 0.390 | MULTICOMB's \|Z\| = 2 crossing 0.395 on the floored route, rounded |
| A alt | 0.350 | crossing 0.348 |
| shape x1, x2, xc | 0.1, 0.3, 1.0 | the one shape in MULTICOMB's list that closes; xc/x2 = 3.33 off JLS1's frozen grid |
| feasibility continuation | r^-2 tail | chosen after the frozen reading (0.052 in G11R2's z = 0 form) made A infeasible |

On JLS1's frozen grid (66 key-T shapes), with A free up to each shape's frozen-rule A_max, **0 / 66 shapes close
G13a on either footing**. Only (0.05, 0.3, 0.9) and (0.1, 0.3, 0.9) close, and only with the r^-2 tail
(A 0.363 / 0.321 and 0.388 / 0.341). The pass is a fit at the line, not a test.

## 6. Controls

| control | result |
|---|---|
| K0 ZN4 G-OUT-M3 at A = 0 | +4.408134 / +4.073681 exact: PASS |
| K0 JLS1 e2 key L (0.2, 0.75, 2.75) on the floored route | +2.22516 (A 0.1539) / +1.99560 (A 0.1577) vs +2.225 / +1.995: PASS |
| K1 G13A_CONV floor and signed rows | +2.04004 / +1.99776, +1.98276 / +1.94531, all within 1.6e-5: PASS |
| K1 G13A_CONV exact row | FAIL by +0.192 / +0.148 because the source formula is wrong (D2); K1b replica +1.81240 / +1.80168: PASS |
| K1b correct exact vs own miscentred | 0.004 canonical PASS; 0.0126 alt FAIL against D2's 0.01. The gap measures miscentring (exact has none), not numerics; K2 tests the numerics at d = 0 |
| K2 planted signed shell 1-3 Mpc | own 1.6e-5 (after D1's 8000 nodes; 1.7e-4 at 3000 failed 1e-4 first), signed record kernels 4.1e-3, floored returns > 0 on all 6 negative bins: PASS |
| K2 miscentred convergence (256 vs 1024 phi) / SIS all routes | 1.5e-4 / 3.6e-3: PASS |
| MUTATE M1 floor put into my own projection | Z 2.009 -> 2.080 (moves past the record's 2.040): PASS |
| MUTATE M2 sign flip | all eight Z_out 6.15-6.83: PASS |
| MUTATE M3 A = 0 | returns +4.408134 / +4.073681: PASS |
| Lean | `VG13.lean` exit 0 (words, feasibility, G-MID-T3, the G13a word, the unchanged 10 / 4 count); `VG13_MUTATE.lean` exit 1 (canonical Z moved inside the line; `decide` disproves) |

## 7. By-hand guess against the outcome

**Right:** the floor is real in the (e2) path, biases Z_out high by about 0.05, and does not touch the record's A = 0
word; the data are not floored. C0 is infeasible. A, the shape and the continuation are tuned. G11a fails, the CMB is
fine, and G10a is NOT GRADED.
**Wrong or learned:**
- I guessed own_mis about +1.98 / +1.95 (passing). It reads +2.009 / +1.962, so canonical fails. The record
  kernels' log-interpolated projection carries about 1 % of numerical lift.
- I did not foresee that G13A_CONV's "exact" row was a formula bug.
- I guessed G-OUT-Mall would stay above 2. It drops to +1.18 / +1.61.
- I guessed C1 / C2 A_max at 0.15-0.35. With JLS1's rho_b(z) they read 0.37 / 0.32.
- The floor also reaches miscentred positive profiles at R < d. That changes no graded word.

## 8. Files

`FROZEN_CRITERIA.md` (a9002b0f98), `DEPARTURES.md` (D1-D5), `vg13.py` -> `vg13.json` / `vg13.out`
(log `run_main.txt`, stderr `run_main_err.txt`: one harmless RuntimeWarning from `np.where` evaluating the unused
branch of the K1b replica), `vg13_make_lean.py` -> `VG13.lean` / `VG13_MUTATE.lean` / `*_lean.out`,
`ERRATUM_PROPOSAL.md`. No raw data, no home paths, no names.
