# ARA7 engine — result (kernel-only draws first, at the coordinator's priority)

**2026-12-04: the full grammar (3,712 draws) has been run. See `RESULT_FULL_RUN.md`: no survivor; 74 draws are reported under the post hoc reading (a').**

- **Calibration: PASS** (8 / 8 cases of section 4 and 7 / 7 tool checks, both footings, same code; two fixes found by
  calibration were logged and re-run; both planted twins are caught).
- **Draws evaluated: the 14 kernel-only draws** (screen none, content none, clock off; one-field AQUAL and QUMOND-type;
  mu_2, mu_3, mu_4, mu_5, mu_10, beta-QUMOND 2.5 and the owner's mu_exp). **By first failing gate: G1 12, G6 2 (mu_10 on
  both couplings).** No draw reaches G2 in the frozen order. The rest of the grammar (3,712 draws) is **NOT EVALUATED**: the
  coordinator's 30-minute instruction; the driver is written, not run.
- **SURVIVOR PENDING AUDIT: none.**
- **POST HOC (a') (D2: gamma_v 1.10-1.15 and pooled excess +0.01..+0.04, from the same force law): REPORTED for none.**
  The nearest are mu_exp (gamma_v 1.035-1.083, pooled excess +0.018..+0.034) and mu_2 (gamma_v 1.025-1.049, excess
  +0.018..+0.028): their binned excess sits in the window, their gamma_v below it. Both die at G1 (mu_exp 3.7-5.2x Park,
  mu_2 2.8-3.9x).
- **POST HOC (b) (gamma_v - 1 <= 0.01): REPORTED for 10 draws** (mu_3, mu_4, mu_5, mu_10, beta 2.5; AQUAL and QUMOND):
  gamma_v 0.986-1.005 through ARA5's pipeline, bins at Newton (chi2_0 20-29; Newton times 1.04 gives chi2_c 4.0-5.8).
  Every word above is POST HOC information beside the gates. The registered label is UNDECIDED; no draw is excluded by it.
- **The map in one line:** among one-argument kernels, the Park quadrupole passes only for sharp members (mu_10 here; mu_4
  passes canonical only, mu_5 fails alt at 1.18-1.27x), and every kernel sharp enough to pass it is Newtonian at wide-binary
  separations (gamma_v 0.99-1.00) and is killed by the outer globular clusters (G6, 9 / 9 cells, quoted). Carried by a
  dynamical clock, every kernel here except form B's simple mu dies at H0 as well.

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings (`outcome_map_dr4.out`, 8dd8f50f84). G15 reads
> NOT DECIDED for every draw. Readings (a'), (b) and every DR4 number below are POST HOC lines beside the gates, never gates.
> Nothing here confirms or supports any theory. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.
> Form B stays the form the record closes on. Adopts nothing. Commits nothing.

## 1. Calibration (FROZEN_CRITERIA section 4): PASS, 8 / 8 cases and 7 / 7 tool checks, both footings, same code

`ara7_calibration.out` / `.json` (engine sha256 recorded; the kernel rows refuse to run unless the record reads PASS, no
twin, and the sha256 matches the engine file they import).

| case | must read | reads |
|---|---|---|
| 1 nu_RAR, one field, no screen | G1 FAILS, 6.13x / 6.89x Park within 2 % | 6.133x / 6.894x: FAILS |
| 2 mu_10, one field, no screen | G1 PASSES, G2 FAILS (gamma_v about 1.00) | G1 0.191x / 0.503x; gamma_v [0.9989, 0.9989] / [0.9967, 0.9967]: G2 FAILS |
| 3 v3s Lstar 21.7 / 22.9 pc | G1 PASSES; G2 Newtonian | G1 PASSES (C6 floor 0.069 / 0.063 pc); gamma_v 1.0002 / 1.0005 |
| 4 simple mu, fixed Lstar 0.09 pc | G3 FAILS, Mars within x2 of 1.27e4 | hedgehog 1.72e-11 m/s^2: Mars 1.23e4x, Saturn 2.46e3x: FAILS |
| 5 nu_RAR unscreened | G6 FAILS 9 / 9 | 9 / 9 per footing (quoted, G6 lane) |
| 6 nu_RAR | (a) chi2 within 10 % of 37.5 / 74.5 | 37.5 / 74.5 (QUMOND, ARA5's M1 route); (a') beside: cleanest third +0.0991 / +0.1228, its lowest-acceleration third +0.1515 / +0.1868 (DR4BT1: 0.099 / 0.123, 0.152 / 0.187) |
| 7 isotropic split field, nu_RAR | gamma_v 1.23-1.33 | [1.2514, 1.2739] / [1.3017, 1.3292] |
| 8 nu_RAR, clock-carried | H0 FAILS | FAILS: x(1 - mu) peaks at x = 3.19 (famN: 3.187 a0) and falls |

Tool checks: T1 the copied CW1 solver with xi = 0 equals ARA5's to 0.0; T2 the KT7 QUMOND integral gives nu_RAR's plain
QUMOND |Q2| = 2.4645e-26 (ARA2 / ARA3a's number); T3 it gives KT16's simple-nu q = 0.3476 (KT16: 0.348); T4 the second route
(CW1's l = 2 multipole) agrees with T2 to 1e-5; T5 the isotropic split-field solver (ARA3a, kernel swapped in memory) gives
4.396e-30 (ARA3a: 4.4e-30); T6 e4's V1 anchors 1.1614 / 1.1814, 1.1917 / 1.2267 reproduced inside this run; T7 form B's
simple mu meets the clock-inertia condition.

**Fixes found by calibration, logged in `CALIBRATION_FIXES.md` and re-run from the start:** F1, a unit slip in check T4 (a
second factor 1.5; no gate used it); F2, check T6 read from a call whose two-body benchmark was mu_10's (moved to a nu_RAR
call; no gate word changes).

**Planted twins (both caught by calibration):**
- `ARA7_TWIN=H0`: clock inertia read as (x mu)' instead of (x (1 - mu))'. Calibration FAIL 7 / 8: case 8 reads PASSES
  (`ara7_calibration_TWIN_H0.out`, exit 1).
- `ARA7_TWIN=G3`: the v3s hedgehog length read 10x too short. Calibration FAIL 7 / 8: case 4 reads Mars 1.23e6x, outside
  the factor 2 of 1.27e4 (`ara7_calibration_TWIN_G3.out`, exit 1).

## 2. The kernel-only draws (screen none, content none, clock off; one-field AQUAL and QUMOND-type)

Gates (frozen order; H0 printed for a clock carrier, not applicable to these clock-off draws):

| kernel | coupling | H0 if clock-carried | G1 \|Q2\| / Park, can / alt | G3 worst planet ratio | G6 | R (record) | G2 frozen estimator [tm, corr], can / alt | first FAILS |
|---|---|---|---|---|---|---|---|---|
| mu_2 | AQUAL | FAILS (peak x 0.79) | 3.01 / 3.91 FAILS | 2.78 (tide) | FAILS (quoted 9/9) | not Cassini-safe; f28 | [1.026, 1.034] / [1.052, 1.057] | **G1** |
| mu_2 | QUMOND | FAILS | 2.75 / 3.47 FAILS | 2.46 | FAILS (stand-in) | same | [1.034, 1.036] / [1.059, 1.059] | **G1** |
| mu_3 | AQUAL | FAILS (0.58) | 1.66 / 2.52 FAILS | 1.79 | FAILS (bracketed) | loses to nu_RAR in >= 99.8 % | [0.999, 0.999] / [1.009, 1.007] | **G1** |
| mu_3 | QUMOND | FAILS | 1.57 / 2.34 FAILS | 1.66 | FAILS (bracketed) | same | [1.001, 1.001] / [1.014, 1.009] | **G1** |
| mu_4 | AQUAL | FAILS (0.53) | 0.99 / 1.74 FAILS (alt) | 1.23 | FAILS (bracketed) | same | [0.991, 0.991] / [0.994, 0.994] | **G1** |
| mu_4 | QUMOND | FAILS | 0.94 / 1.62 FAILS (alt) | 1.15 | FAILS (bracketed) | same | [0.991, 0.996] / [0.997, 0.997] | **G1** |
| mu_5 | AQUAL | FAILS (0.51) | 0.64 / 1.27 FAILS (alt) | 0.90 | FAILS (bracketed) | same | [0.996, 0.996] / [0.989, 0.989] | **G1** |
| mu_5 | QUMOND | FAILS | 0.60 / 1.18 FAILS (alt) | 0.84 | FAILS (bracketed) | same | [0.996, 0.996] / [0.994, 0.989] | **G1** |
| mu_10 | AQUAL | FAILS (0.50) | 0.19 / 0.50 PASSES | 0.36 PASSES | **FAILS 9/9 (quoted, G6 lane)** | same | [0.999, 0.999] / [0.997, 0.997] FAILS | **G6** |
| mu_10 | QUMOND | FAILS | 0.17 / 0.44 PASSES | 0.31 PASSES | **FAILS (AQUAL row, stand-in)** | same | [0.999, 0.999] / [0.997, 0.997] FAILS | **G6** |
| beta 2.5 | AQUAL | FAILS (0.53) | 1.40 / 2.11 FAILS | 1.50 | FAILS (bracketed) | D7c: graded SPARC passes, summed dchi2 z -5.5 | [1.001, 1.001] / [1.009, 1.009] | **G1** |
| beta 2.5 | QUMOND | FAILS | 1.33 / 1.97 FAILS | 1.40 | FAILS (bracketed) | same (CT2 row 4 class) | [1.001, 1.001] / [1.009, 1.009] | **G1** |
| mu_exp | AQUAL | FAILS (1.0) | 4.11 / 5.22 FAILS | 3.71 | FAILS (bracketed mu_2..simple) | vs nu_RAR UNDECIDED | [1.041, 1.041] / [1.079, 1.084] | **G1** |
| mu_exp | QUMOND | FAILS | 3.68 / 4.47 FAILS | 3.17 | FAILS (bracketed) | same | [1.049, 1.049] / [1.094, 1.097] | **G1** |

G15 for every row: NOT DECIDED. Rows after the first FAILS are printed as information (the coordinator asked for every
number); they do not change the first failing gate.

The two DR4 statistics, POST HOC (same force law, ARA5's code; distances in sigma; never gates):

| kernel | coupling | gamma_v ARA5 pipeline can / alt | from gamma-hat (total sigma) | from the cleanest third | pooled binned excess can / alt | ARA5 chi2_0 | D1 cleanest third (lowest-acc third) | (a') D2 | (b) | registered label |
|---|---|---|---|---|---|---|---|---|---|---|
| mu_2 | AQUAL | 1.0250 / 1.0431 | -1.79 / -2.00 | -0.62 / -0.58 | +0.018 / +0.026 | 10.6 / 5.8 | +0.019 / +0.028 (+0.028 / +0.042) | not reported (gamma) | not reported | not excluded |
| mu_2 | QUMOND | 1.0294 / 1.0487 | -1.72 / -1.90 | -0.55 / -0.49 | +0.019 / +0.028 | 9.7 / 4.8 | +0.020 / +0.030 (+0.031 / +0.046) | not reported (gamma) | not reported | not excluded |
| mu_3 | AQUAL | 0.9950 / 1.0019 | -2.27 / -2.72 | -1.08 / -1.28 | +0.003 / +0.006 | 24.2 / 20.9 | +0.003 / +0.006 (+0.003 / +0.008) | not reported | REPORTED | not excluded |
| mu_3 | QUMOND | 0.9969 / 1.0050 | -2.24 / -2.67 | -1.05 / -1.23 | +0.004 / +0.007 | 23.7 / 19.9 | +0.003 / +0.007 (+0.004 / +0.010) | not reported | REPORTED | not excluded |
| mu_4 | AQUAL | 0.9900 / 0.9887 | -2.34 / -2.95 | -1.15 / -1.50 | +0.000 / +0.001 | 27.8 / 27.2 | -0.000 / +0.000 (-0.002 / -0.002) | not reported | REPORTED | not excluded |
| mu_4 | QUMOND | 0.9900 / 0.9900 | -2.34 / -2.93 | -1.15 / -1.48 | +0.000 / +0.001 | 27.6 / 26.6 | +0.000 / +0.001 (-0.002 / -0.001) | not reported | REPORTED | not excluded |
| mu_5 | AQUAL | 0.9887 / 0.9856 | -2.36 / -3.00 | -1.17 / -1.56 | -0.001 / -0.001 | 28.6 / 29.1 | -0.001 / -0.001 (-0.002 / -0.005) | not reported | REPORTED | not excluded |
| mu_5 | QUMOND | 0.9900 / 0.9869 | -2.34 / -2.98 | -1.15 / -1.54 | -0.001 / -0.001 | 28.5 / 28.8 | -0.001 / -0.001 (-0.002 / -0.004) | not reported | REPORTED | not excluded |
| mu_10 | AQUAL | 0.9937 / 0.9912 | -2.29 / -2.91 | -1.10 / -1.46 | -0.000 / -0.001 | 28.1 / 28.9 | -0.000 / -0.001 (-0.001 / -0.002) | not reported | REPORTED | not excluded |
| mu_10 | QUMOND | 0.9937 / 0.9912 | -2.29 / -2.91 | -1.10 / -1.46 | -0.000 / -0.001 | 28.1 / 28.7 | -0.000 / -0.001 (-0.001 / -0.002) | not reported | REPORTED | not excluded |
| beta 2.5 | AQUAL | 0.9981 / 1.0019 | -2.22 / -2.72 | -1.03 / -1.28 | +0.004 / +0.006 | 23.6 / 21.1 | +0.004 / +0.006 (+0.004 / +0.008) | not reported | REPORTED | not excluded |
| beta 2.5 | QUMOND | 0.9987 / 1.0050 | -2.21 / -2.67 | -1.02 / -1.23 | +0.004 / +0.007 | 23.3 / 20.4 | +0.004 / +0.007 (+0.005 / +0.009) | not reported | REPORTED | not excluded |
| mu_exp | AQUAL | 1.0350 / 1.0706 | -1.63 / -1.52 | -0.46 / -0.12 | +0.018 / +0.030 | 10.2 / 3.7 | +0.019 / +0.032 (+0.031 / +0.054) | not reported (gamma) | not reported | not excluded |
| mu_exp | QUMOND | 1.0450 / 1.0831 | -1.47 / -1.30 | -0.31 / +0.10 | +0.020 / +0.034 | 8.4 / 2.8 | +0.022 / +0.037 (+0.037 / +0.064) | not reported (gamma) | not reported | not excluded |

References on the same scale: nu_RAR (Arm A, QUMOND) gives chi2_0 37.5 / 74.5 and a cleanest-third excess +0.099 / +0.123
(calibration case 6); Newton gives chi2_0 27.7 and, times 1.044, chi2_c 5.1 (ARA5). Measured: pooled r_b +0.031 to +0.104
per bin; cleanest third +0.010 +- 0.015, its lowest-acceleration third +0.044 +- 0.022 (DR4BT1); VET1 survivors +0.035.
Seven binned r_b per draw and footing, and the low-minus-high mass difference at fixed separation (every kernel here
predicts +0.000 to +0.011, against the measured +0.061 +- 0.019), are in `ara7_draws.csv` / `ara7_draws.md` and the
`ara7_kernel_only_*.out` files. ARA5's pipeline gamma_v carries about 0.009 realisation error (4 realisations).

How each column is made:
- **H0** applies only to a clock-carried draw; these draws are a plain scalar (clock off), so it is printed for the reader:
  every kernel except form B's simple mu violates (x q)' >= 0 with q = 1 - mu (CFG188 H2, C3): x q(x) peaks at x = 0.79
  (mu_2), 0.58 (mu_3), 0.53 (mu_4), 0.51 (mu_5), 0.50 (mu_10), 0.53 (beta 2.5), 1.0 (mu_exp, the record's (1 - y) e^-y),
  3.19 (nu_RAR). Carried by a dynamical clock, each of them dies at H0.
- **G1** at the primary field 1.778e-10 m/s^2, Park two-sigma 5.2e-27 s^-2, both footings: AQUAL with ARA2's solver and the
  kernel's mu; QUMOND with KT7's integral (checked T2-T4).
- **G3**: monopole from CW1's multipoles with the kernel's nu (for AQUAL a QUMOND STAND-IN; the margins are orders of
  magnitude), and the tide (2/3) Q2 r with the draw's own Q2, against Mars 1.4e-15 and Saturn 7.0e-15 m/s^2.
- **G6**: QUOTED from the G6 lane (`gateG6_outer_globulars/g6_arm_a_globulars.out` lines 89-106: nu_RAR, mu_2, mu_10 9 / 9
  per footing; D10's AQUAL row for simple mu, lines 52-69). mu_3, mu_4, mu_5 and beta 2.5 are BRACKETED between mu_2 and
  mu_10 (same deep regime, nu = y^-1/2 (1 + O(y^(n/2)))); mu_exp is BRACKETED between mu_2 and simple (nu = y^-1/2 + 1/4 + ...).
  The QUMOND rows use the AQUAL row as a STAND-IN. Not re-run (the deep regime is the same; the coordinator's instruction).
- **R** (rotation curves), QUOTED: STANDING.md line 387 in the current file (the coordinator's 386): "with a0 and the disc M/L
  profiled, mu_10 and every Cassini-safe mu_n (n >= 3) lose to nu_RAR on SPARC in >= 99.8 % of paired galaxy resamples,
  while mu_exp vs nu_RAR is undecided"; line 389 (the coordinator's 388), f28: "the Cassini boundary is n = 4 and the galaxy
  data reject every n >= 3". beta 2.5: D7c README (passes the graded SPARC statistic, worst z -1.5 to -1.9; the summed-dchi2
  statistic disfavours it at z -5.5 to -5.8 / -4.8 to -5.2). R is not in ARA7's gate order (G10); it is printed as the record
  states it.
- **G2**: e4's frozen estimator (`famE_distance_screening/e4_wb_gamma.py`, one_seed, imported read-only), [total-mass,
  corrected] with the kernel's own two-body benchmark; the AQUAL boost tables from e3's solver with the kernel's mu swapped in
  memory; the QUMOND tables from CW1's solver. PASSES iff the interval overlaps Arm A's band on both footings.
- **POST HOC, the two DR4 statistics of D2, both through ARA5's code from the same force law:** gamma_v through the frozen
  pipeline (ARA5's `pipe_gamma`, exec'd read-only: model medians on 1,000,000, four 30,000-pair realisations, the
  mu-averaged boost as ARA5 does for M1; realisation error about 0.009), and the seven binned r_b on the 7,416 DR4 pairs
  (ARA5's catalogue-pair route), with the pooled binned excess (inverse-variance weighted mean of the seven r_b with the
  registered errors, as ARA5's T2a). Distances: from the registered gamma-hat in total sigma (1.1375 +- 0.0629 / 1.1575 +-
  0.0572) and from the cleanest RUWE third (1.065 +- 0.065 / 1.0775 +- 0.059). D1's cleanest-third line (DR4BT1's masks
  rebuilt by `ara7_bt1_masks.py`, checks K1 and K2 equal DR4BT1's json to 1e-9) and the low-minus-high mass difference at
  fixed separation (information) beside. (a') per D2: REPORTED iff gamma_v in 1.10-1.15 and pooled excess in +0.01..+0.04
  (both footings). (b): REPORTED iff gamma_v - 1 <= 0.01.
- **Against the registered DR4 label**: UNDECIDED. The screened form is excluded only at gamma-hat >= 1.1887 / 1.1716 and
  the law-first form only at <= 0.9727 / 1.0201; the measured 1.1375 / 1.1575 crosses neither line, so no draw is excluded
  by the label as it stands.

## 3. Deduplication (section 5), applied before any computation

Quoted, not re-evaluated: unscreened AQUAL with the law's mu (ARA2; CT2 step 1 row 1) dies at G1; unscreened QUMOND with
nu_RAR or simple nu (CT2 row 2; KT16 7.88x / 9.05x) dies at G1; beta >= 2.5 QUMOND (CT2 row 4, D7c) was "not the law" on the
record's Hees line; isotropic split field with nu_RAR is family A (dead at G2); any draw carried by a moving clock is family
N (dead at G2, Newtonian; and at H0 for every kernel but simple); simple mu with v3s Lstar is family S (ARA6: G3 / G6).
In the kernel-only table, the beta 2.5 QUMOND row is the CT2 row 4 class: its numbers here are printed as information at
the coordinator's request; its word is the quoted one where they differ.

## 4. What was not done (time; the coordinator's 30-minute instruction)

- **The rest of the grammar is NOT EVALUATED.** `ara7_engine.py run` (all 3,712 draws: 8 kernels x 3 couplings x 38 screens
  (+3 isotropic lengths) x clock on / off x content none / CDE, with the stated grids Lstar 0.01-100 pc, eps 0.25-2,
  L0 in {1, 2, 4} r_M and 10 pc, p in {0, 1/4, 1/3, 0.45, 1/2, 1}) is written and its gate functions are the ones calibrated
  above, but the driver itself was NOT RUN and is untested. Its stand-ins are stated in the code: G6 for a filtered law by
  the Plummer monopole suppression (FAILS if >= 80 % of the phantom survives at R_bin, PASSES if <= 10 %, else NOT
  EVALUATED), the v3s G6 by D10's L*_95 per cell with a per-cluster length, the v3s G2 by CQ2's Route F monopole transfer.
- No survivor exists among the evaluated draws, so no second-route audit was run (section 5's audit applies to survivors).
- Structural rows G4, G5, G7, G9, G13, G14 were not reached by any evaluated draw.

## 5. Reproduce (from this folder)

```
OMP_NUM_THREADS=1 nice -n 10 python3 -B ara7_bt1_masks.py                       # 4 s; K1, K2 vs DR4BT1's json
OMP_NUM_THREADS=1 nice -n 10 python3 -B -W ignore ara7_engine.py calibrate       # ~1 min; 8/8 cases, 7/7 checks; exit 0
ARA7_TWIN=H0 OMP_NUM_THREADS=1 nice -n 10 python3 -B -W ignore ara7_engine.py calibrate   # must exit 1 (case 8 misses)
ARA7_TWIN=G3 OMP_NUM_THREADS=1 nice -n 10 python3 -B -W ignore ara7_engine.py calibrate   # must exit 1 (case 4 misses)
for S in mu_2,mu_3,mu_4 mu_5,mu_10 beta_2.5,mu_exp; do OMP_NUM_THREADS=1 nice -n 10 python3 -B -W ignore ara7_kernel_only.py $S & done; wait   # ~6 min, 3 processes
python3 ara7_kernel_table.py                                                      # ara7_draws.csv / .md
```
Python 3 with numpy, scipy as the imported lanes use. Every imported tool is read, never written; the kernel swaps in e3,
e4 and ARA3a are in memory only and restored after each call.
