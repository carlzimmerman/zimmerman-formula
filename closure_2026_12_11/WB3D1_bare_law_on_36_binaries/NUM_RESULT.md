# WB3D1 numbers result

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Criteria: `FROZEN_CRITERIA.md` (commit ee0bbd1050), implemented in `wb3d1.py`; outputs `wb3d1_forecast.*`, `wb3d1.*`,
`wb3d1_MUT.*`; log `run_wb3d1.txt`. Footings never pooled.

## Words (S36, per footing)

- **canonical: NOT SEPARATED / FRAGILE / UNDER-POWERED**
- **alt: NOT SEPARATED / FRAGILE / UNDER-POWERED**

No RESTS ON TWO SYSTEMS (S34 gives NOT SEPARATED on both footings). FRAGILE from B2 (f_out 0), B4 (a^-1.6) and B5
(uncorrected file), each footing. Every known answer passes and both mutations bite, so no NOT EVALUABLE.
## Known answers (all before vp or vr was read)

- K0 PASS: vis-viva max dev 5.0e-14, |L| 1.2e-15 (lines 1e-10); own RK4 two-body integration, rel. position 3.2e-14 /
  9.7e-14 / 7.1e-13, velocity 4.6e-14 / 1.2e-13 / 7.1e-13 (line 1e-8); library <u_p^2 + u_r^2> 0.590246 vs 0.590130 (+0.020 %).
- K1 PASS: mean lambda-hat -0.028 can / -0.016 alt; coverage of 0: 0.707 / 0.673.
- K2 PASS: mean lambda-hat 0.960 / 0.958; coverage of 1: 0.660 / 0.657.
- K3 PASS: nu = 1 gives |T| = 0.0 exactly (36 x 50 mocks).
- K4 PASS: eta_N 1.244397 / 0.960618; sqrt(B_avg) x 0.1-3: 1.00494 1.09577 1.17811 1.18133 1.18148 / 1.00494 1.09695
  1.20972 1.21762 1.21792 (max dev 3.9e-5 / 7.6e-5); eta 1e-6: B_avg = nu(1/x^2) to 6.5e-11. Solver block sha 9d4a912cc3bddfd8.
- K5 PASS: v_c(SI)/vc(file) - 1 in [-0.00117, +0.00298].
- K6 PASS: held-out Newton fraction p_N <= 0.02275: 0.0215 / 0.0330; bare law p_L <= 0.02275: 0.0270 / 0.0250 (line 0.05).
- K7 PASS: |T(seed 1) - T(seed 2)| Newton mock 0.041 / 0.026, law mock 0.156 / 0.044 (lines 0.431 / 0.488).

## Forecast (written 21:21:41Z, before the velocity values were read at 21:21:57Z)

| footing, sample | T Newton | T bare law | sep (Newton sd) | P(law sample -> Newton EXCLUDED) | P(Newton sample -> law EXCLUDED) |
|---|---|---|---|---|---|
| can S36 | -2.168 +- 1.724 | +3.233 +- 3.143 | 3.13 | 0.353 | 0.125 |
| can S34 | -2.066 +- 1.676 | +3.065 +- 3.075 | 3.06 | 0.323 | 0.099 |
| alt S36 | -2.922 +- 1.950 | +4.486 +- 3.795 | 3.80 | 0.490 | 0.193 |
| alt S34 | -2.785 +- 1.896 | +4.282 +- 3.728 | 3.73 | 0.479 | 0.200 |

Both footings are under 0.5, so UNDER-POWERED is printed beside every word (alt only just: 0.4898).
## Real data

| footing | sample | T | p_N | p_L | Newton | bare law | lambda-hat [interval] | word |
|---|---|---|---|---|---|---|---|---|
| can | S36 | 0.942506 | 0.04602 | 0.24715 | ALLOWED | ALLOWED | 1.50 [0.30, 2.10] | NOT SEPARATED |
| can | S34 | 0.281641 | 0.08732 | 0.18591 | ALLOWED | ALLOWED | 0.50 [0.10, 1.00] | NOT SEPARATED |
| can | S75 | 4.409937 | 0.00103 | 0.32953 | EXCLUDED (narrow) | ALLOWED | 2.70 [2.00, 3.00] | (beside) SEPARATES ON THE BARE LAW'S SIDE |
| alt | S36 | 1.002576 | 0.03207 | 0.18208 | ALLOWED | ALLOWED | 1.30 [0.25, 1.80] | NOT SEPARATED |
| alt | S34 | -0.043333 | 0.08172 | 0.11307 | ALLOWED | ALLOWED | 0.40 [0.10, 0.85] | NOT SEPARATED |
| alt | S75 | 5.105756 | 0.00040 | 0.21972 | EXCLUDED | ALLOWED | 2.30 [1.65, 2.80] | (beside) SEPARATES ON THE BARE LAW'S SIDE |

S75 canonical p_N = 0.00103 (103 of 100,000 Newton sums) against the line 0.00135. S75 is beside, with no word.
## Brackets (S36; * = Gaussian tail, fewer than 5 mocks beyond T)

| bracket | can T, p_N, p_L -> word | alt T, p_N, p_L -> word |
|---|---|---|
| B2 f_out 0 | 8.534, 2.6e-10*, 0.846 -> SEPARATES ON THE BARE LAW'S SIDE | 9.418, 8.9e-11*, 0.764 -> SEPARATES ON THE BARE LAW'S SIDE |
| B2 f_out 0.15 | 0.478, 0.0880, 0.227 -> NOT SEPARATED | 0.333, 0.0747, 0.168 -> NOT SEPARATED |
| B1 alpha 0 | -0.397, 0.1078, 0.0789 -> NOT SEPARATED | -0.723, 0.0813, 0.0393 -> NOT SEPARATED |
| B1 alpha 1.39 | 1.396, 0.02779, 0.345 -> NOT SEPARATED | 1.493, 0.02502, 0.241 -> NOT SEPARATED |
| B3 mass sigma 0.042 | 1.337, 0.03376, 0.324 -> NOT SEPARATED | 1.409, 0.02787, 0.237 -> NOT SEPARATED |
| B4 a^-1.6 | 2.078, 0.0161, 0.414 -> LEANS TO THE BARE LAW | 2.184, 0.01432, 0.318 -> LEANS TO THE BARE LAW |
| B5 uncorrected file | 10.947, 1.2e-14*, 0.962 -> SEPARATES ON THE BARE LAW'S SIDE | 11.502, 1.1e-13*, 0.914 -> SEPARATES ON THE BARE LAW'S SIDE |
| B6 eta 1.4647 / 1.1513 | 1.015, 0.04648, 0.291 -> NOT SEPARATED | 1.132, 0.03238, 0.225 -> NOT SEPARATED |
| B6 field 2.078e-10 | 1.032, 0.05204, 0.305 -> NOT SEPARATED | 1.146, 0.03793, 0.246 -> NOT SEPARATED |
| B7 B_avg | 1.065, 0.04113, 0.270 -> NOT SEPARATED | 1.144, 0.03434, 0.202 -> NOT SEPARATED |

Narrow lines: B1 alpha 1.39 alt p_N 0.02502 and B3 alt 0.02787 against 0.02275 (not met); B4 0.0161 / 0.01432 (met).
Beside rows:

- Constant boost (direct sums, footing independent): S36 Gamma-hat 0.070 [0.050, 0.095] (G_eff/G_N 1.38); S34 0.025
  [0.005, 0.050] (1.12). Paper: 0.102 (+0.028, -0.021) and 0.042 (+0.027, -0.024); the paper's rows use an acceleration
  cut and the velocity direction, this lane does not. G_eff = 1.4 G_N: ln L(1.4) - ln L(Newton) = +1.949 (S36), -0.761 (S34).
- Per-binary table: `wb3d1.out` / `wb3d1.json` (row, s/r_M, sqrt(B_avg) at r = s, t per footing, outlier
  responsibilities, ESS). Rows 3 and 59: t = +0.040 / +0.070 and +0.621 / +0.976; their outlier responsibility under
  Newton is 0.999 and 0.994.
- Speed above sqrt(2 B_avg(s/r_M)) v_c (counted, never cut): S36 Newton 4 (rows 3, 33, 42, 59), bare law 3 can / 2 alt;
  S34 2 / 1 / 0; S75 17 / 16 / 15.

Combination row (information only; DR4 label stays UNDECIDED): (z_DR4 + z_N)/sqrt 2: canonical S36 z_N 1.6847 -> 2.740; S34 1.3574 -> 2.508; alt S36 1.8512 -> 3.254; S34 1.3936 -> 2.930.

Mutations (`wb3d1_MUT.*`): M1 (x 1.5): T 12.256445 / 14.236721, p_N 0 (Gaussian tail) / 0: bites. M2 (x 0.7): T -6.115643 / -7.368725, p_L
0.00146666 / 0.000892023 (Gaussian tail) against 0.02275: bites.

Numerics: 3,000,000-draw library (seed 1); per binary a nearest-grid-point template with bins sigma/4 in both velocity
coordinates, convolved exactly at each datum over +-8 sigma; outlier density by quadrature. The bins rule holds for
every binary. The library's ESS at the real datum is under 1,000 for one S36 binary (row 59: 21 / 48). Template minus
direct-sum ln Z_bound at the real datum: at most 0.053 on S36 (row 3) and 0.334 on S75 (row 68, outlier-dominated, t = 0).
2,000 calibration mocks per binary, truth and footing, 2,000 held out, 100,000 sums.
## Departures (stricter reading taken)

1. Sign of the line-of-sight datum: the model's u_r is the line-of-sight component of v_B - v_A, matching the separation
   A -> B used in mu. The vr column equals -(RV_B - RV_A) on 75 of 75 rows, so the datum is -vr / v_c. The rule was fixed
   in code before the read.
2. Two known answers were checked on both footings (K1, K2, K6, K7), and K7 on a Newton mock and a bare-law mock. Both
   are stricter than the criteria.
3. Where the template window gives Z_bound = 0 for a real datum, an exact log-sum over the library is used (409 cases,
   mostly rows 18, 68, 71, 73, 74 of S75 and the B5 row 59; M1 data 1,854). Mocks get no fallback. Under B2 f_out = 0,
   some bare-law mocks therefore get T = +inf, so that distribution's mean and sd are not finite. Its p-values are
   empirical, apart from the starred Newton tail.
4. "Speed above sqrt(2 B_avg)" is evaluated at r = s, with the nominal mass and no errors.
## Anything that looks wrong (flagged, not explained)

- The solver's B(x, mu) is not even in mu (x = 3, mu = +-0.6: 1.328 vs 1.465 canonical). With the separation taken
  A -> B, swapping the A / B labels changes the prediction. B7 (sphere average) leaves the word unchanged.
- The bilinear table differs from direct `gamma` by up to 1.0 % near mu -> 1, x ~ 1 (0.02 % of random points; median 2e-6).
- B5 moves T from 0.94 to 10.9: the RV corrections and the inflated vr_err drive the result.
- The S36 statistic leans on rows 3 and 59 through the outlier term. Newton gives them responsibility 0.99, and the
  bare law gives 0.96 / 0.53 (canonical).

Limits (as frozen): POST HOC with respect to the paper's values; two velocity data only (no velocity direction, no l.o.s.
separation); boost on a Kepler orbit; QUMOND with the bare law's nu; total mass; one uniform field; G2 and G15 unchanged.
