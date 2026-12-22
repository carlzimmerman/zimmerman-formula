# HFL1 blind repeat: own reading, own solver

Information only. Footings never pooled. kappa = 1/2, 5.41 and L* are fitted.
Rerun order: b_read.py, b_refit.py, b_checks.py, b_full2d.py, b_predict.py (paths are arguments: SCRATCH/.../pdf and a 220 dpi image of page 11 of Wang et al.).

## 1. Reading (K1 passes)

| red bin | points used | f refit | f printed | difference / error | error ratio |
|---|---|---|---|---|---|
| z1 10.0 | 7 | 0.196 +- 0.049 | 0.200 +- 0.049 | -0.08 | 1.01 |
| z1 10.5 | 8 | 0.138 +- 0.036 | 0.141 +- 0.037 | -0.07 | 0.99 |
| z1 11.0 | 10 | 0.160 +- 0.040 | 0.165 +- 0.043 | -0.13 | 0.94 |
| z2 10.0 | 6 | 0.169 +- 0.069 | 0.178 +- 0.070 | -0.13 | 0.98 |
| z2 10.5 | 8 | 0.107 +- 0.032 | 0.109 +- 0.034 | -0.05 | 0.96 |
| z2 11.0 | 10 | 0.150 +- 0.032 | 0.152 +- 0.033 | -0.07 | 0.98 |
| z3 10.0 | 4 of 6 | 0.027 +- 0.260 | 0.638 +- 0.277 | -2.20 | 0.94 |
| z3 10.5 | 8 | 0.040 +- 0.050 | 0.051 +- 0.052 | -0.22 | 0.96 |
| z3 11.0 | 9 | 0.163 +- 0.042 | 0.179 +- 0.044 | -0.37 | 0.96 |

z3 10.0 cannot be refitted: two of its six markers lie outside the plot. Two other markers outside the frame were placed from their visible lower cap plus the panel's error.
Blue, nine bins: all within 0.31 printed errors, error ratios 0.96 to 1.01; combined 0.106 +- 0.050 (printed 0.101 +- 0.051).
The fitted r200 agrees with the grey zones to about 5 per cent (red), so the axes are physical kpc/h and h Msun/pc^2 with h = 0.67, as labelled.
Histograms: my sums are 6 to 10 per cent ABOVE most of the printed lens counts (only the shape is used), and 11 to 19 per cent above in the sparse bins. They do not simply "return the printed counts".

## 2. P1

Observed = printed f_h, redshifts combined with inverse variance. [lo, hi] = seven brackets in quadrature.
Solver: spherical solution plus linear l = 2 perturbation, for both laws; a full non-linear run of FLAT-Q at q = 0.9, 0.68, 0.4 gives 1.00, 0.98, 0.87 of the linear answer, and that factor is applied to all laws. FLAT-A was not run fully non-linear.

| column | observed | law | canonical | word | alt | word |
|---|---|---|---|---|---|---|
| red 10.0-10.5 | 0.202 +- 0.039 | FLAT-A | 0.036 [0.016, 0.074] | SHORT (3.2) | 0.039 [0.017, 0.081] | SHORT (3.05) |
| | | FLAT-Q | 0.036 [0.015, 0.076] | SHORT (3.2) | 0.039 [0.016, 0.083] | SHORT (3.02) |
| red 10.5-11.0 | 0.110 +- 0.022 | FLAT-A | 0.062 [0.033, 0.121] | ENOUGH | 0.068 [0.036, 0.132] | ENOUGH |
| | | FLAT-Q | 0.063 [0.032, 0.122] | ENOUGH | 0.069 [0.035, 0.133] | ENOUGH |
| red 11.0-11.5 | 0.163 +- 0.022 | FLAT-A | 0.086 [0.051, 0.161] | ENOUGH | 0.093 [0.056, 0.175] | ENOUGH |
| | | FLAT-Q | 0.087 [0.052, 0.164] | ENOUGH | 0.095 [0.056, 0.178] | ENOUGH |
| all red | 0.146 +- 0.015 | FLAT-A | 0.069 [0.039, 0.132] | ENOUGH | 0.075 [0.042, 0.143] | ENOUGH |
| | | FLAT-Q | 0.070 [0.038, 0.133] | ENOUGH | 0.076 [0.042, 0.145] | ENOUGH |
| all blue | 0.101 +- 0.051 | FLAT-A | 0.065 [0.022, 0.144] | ENOUGH | 0.071 [0.024, 0.158] | ENOUGH |
| | | FLAT-Q | 0.060 [0.019, 0.140] | ENOUGH | 0.066 [0.020, 0.153] | ENOUGH |
| blue z >= 0.4 | 0.020 +- 0.069 | FLAT-A | 0.057 [0.019, 0.126] | ENOUGH | 0.062 [0.021, 0.138] | ENOUGH |
| | | FLAT-Q | 0.052 [0.016, 0.122] | ENOUGH | 0.057 [0.018, 0.134] | ENOUGH |

ROUND (no a0 in it, so the same on both footings): red 0.003 [0.001, 0.008], 0.009 [0.004, 0.021], 0.018 [0.010, 0.039], all red 0.012 [0.007, 0.027]:
SHORT everywhere (4.9, 4.0, 5.5, 8.1). Blue all 0.006 [0.002, 0.017] and z >= 0.4 0.006 [0.001, 0.015]: ENOUGH, because the blue errors are large.

ENOUGH here means "the most favourable edge reaches the data", not "the law predicts it". The baseline law gives about half of the red measurement
and lies below it by 4.2, 2.1, 3.5 errors in the three columns and 5.2 for all red (FLAT-A canonical; alt 4.1, 1.9, 3.1, 4.8).
The low-mass SHORT is close to its line: without the unreadable z3 bin it is 2.96 and 2.93 (canonical), 2.79 and 2.75 (alt): SHORT, FRAGILE on both (b_no_z3.py, after the fact).
Largest single brackets, all red: outer light x 1.48 / 0.71, light profile x 1.24 (n = 6) or 1.38 (Wang) / 0.70, mass x 1.35 / 0.88, size x 1.26 / 0.78.
Shape with radius: NOT SETTLED in all three red columns, both laws, both footings (chi^2 better for the law's profile by 1.1 to 1.8 only).

## 3. P2, red columns

f_x, stars x 1 then x 1.7. S = SATELLITE-LIKE, N = NOT SETTLED. FLAT-Q agrees with FLAT-A within 0.01 (0.007 in the largest usable case).

| column | FLAT-A canonical | FLAT-A alt | ROUND canonical | ROUND alt |
|---|---|---|---|---|
| 10.0-10.5 | 0.43 +- 0.11 S; 0.90 +- 0.28 S | 0.50 +- 0.14 S; 5.4 +- 2.4 S* | 0.51 +- 0.11 S; 1.13 +- 0.28 S | 0.61 +- 0.14 S; 5.7 +- 2.4 N* |
| 10.5-11.0 | 0.12 +- 0.07 N; 0.06 +- 0.16 S | 0.12 +- 0.08 N; -0.16 +- 0.34 S* | 0.26 +- 0.07 S; 0.37 +- 0.16 S | 0.31 +- 0.08 S; 0.20 +- 0.34 S* |
| 11.0-11.5 | 0.17 +- 0.05 N; 0.18 +- 0.09 S | 0.18 +- 0.06 N; 0.21 +- 0.11 S | 0.33 +- 0.05 S; 0.47 +- 0.09 S | 0.37 +- 0.06 S; 0.58 +- 0.11 S |

(*) in one or two redshift bins the law with stars x 1.7 already uses up the round signal at some radius; those bins are left out and the word carries no weight.
The law's own round pull is 51 to 69 per cent of the measured round signal with stars x 1 canonical (56 to 75 alt), 68 to 91 per cent with stars x 1.7 canonical (74 to 99 alt).

## 4. Points about the frozen text

1. The estimator is right. The paper's Eqs. 10 to 23 give (f - f45) DeltaSigma = (6 I3 - S2)/4 per unit ellipticity, I3 = r^-4 Int r'^3 S2; the outer term cancels. eps = (1-q)/(1+q) is what the lens cut in its Appendix C uses. (Its Eq. 13 seems to have pi/4 where pi/2 is meant; no effect.)
2. ENOUGH is easy to reach. The upper edge is about 1.9 to 2.1 times the baseline and the word then allows 2 more errors. Brackets 1 and 6 both raise star mass, and bracket 2 (Wang) and 3 and 4 all raise the same outer moment. SHORT is therefore a strong word and ENOUGH a weak one; quote the baseline gap beside it.
3. The P2 word SATELLITE-LIKE rewards large errors: -0.16 +- 0.34 and 5.4 +- 2.4 both earn it. A cap on the error is needed. The word should not be read as support where the error exceeds about 0.15.
4. n = 4 as baseline for 10.0-10.5 is generous: light red galaxies usually have lower n. This would make the shortfall there larger.
5. Bracket 2 for blue is ambiguous: "gas disc three times as long" read as 3 times the star disc (used). Read as 3 times the baseline gas disc (6 times the star disc) it gives hi = 0.27 (FLAT-A canonical, all blue); word unchanged.
6. Bracket 4 does not say where "outer light" begins; I used 2 half-light radii. It hardly matters: the factor comes out as 1.48 of a possible 1.5.
7. Bracket 7 does nearly nothing (0.97 to 1.01) in my direction-averaged treatment. A pull aligned with the galaxy's long axis would add a flattening of its own and is not covered; it belongs to P3.
8. Sizes are major-axis sizes. I used round radius = major axis x sqrt(q). Treating them as already round would raise the prediction by roughly (size)^1, about a fifth.
9. Not covered by any bracket: twist between inner light and outer light (lowers), neighbours and satellites (raise), correlation of flattening with size, mass or n (either way), hot gas round or flat.
10. K1's sentence that the histograms return the printed counts does not hold in my reading (see 1).

## Checks

K2 zero. K3 returns 0.2001 for 0.2; with the inner integral dropped it returns negative values. K4: FLAT-Q height 4.50, slope -2.002; FLAT-A slope -1.734 (sqrt 3 = 1.732); frozen slope gives 3.0, flipped sign -7.5.
K5: at huge pull the solver returns the direct projection of the light to 1.000. K6: doubling and quadrupling the solver grid moves A(r) by under 0.1 per cent. Table look-up against direct solve: within 0.06 per cent.

## Not done

Fully non-linear FLAT-A in two dimensions; the full covariance of the points (not published in the figures); triaxial or prolate shapes (at linear order they give the same sky flattening).
