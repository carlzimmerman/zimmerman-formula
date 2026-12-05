# EFT1 departures (append-only; each committed alone before it is used)

## D1 (before the known-answer, forecast and data runs; no outer residual of this lane had been formed)

**Joint permutation of U and T in the forecast and permutation null of samples A and K.** FROZEN_CRITERIA section 4 permutes
(U, its error, its noclu value) within log-D tertiles "keeping every other covariate in place", and permutes T separately
for the pure-tide plant. Permuting U alone would break the U-T correlation of the real sample (corr +0.15 for Chae's U,
+0.90 for the local proxy U_kt), so the forecast would understate the overlap that dilutes and leaks between the two. From
here, in samples A and K the rows (U, error, noclu, T) are permuted together with one permutation within log-D tertiles,
in every forecast realization (Z, F1, F2, F3, the tide plant) and in the data run's permutation null. The leak of the tide
plant into b is the paired difference b(tide plant) - b(Z) of the same realization. Sample C (no T) is unchanged.
Numbers seen: only the inventory's regressor-only correlations.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D2 (after the first known-answer run; before any forecast or data run)

**K1's field-dominated line was a wrong hand limit.** The criteria asked g / g_N at e = 10, x = 0.01 to sit within 2 % of
nu(10). The known-answer run gave -0.0258 against it, so K0-K1 read FAIL. The prescription's own linear limit (x << e) is not
nu(e) but the angle average of the anisotropic response, nu(e) (1 + L / 3) with L = d ln nu / d ln y at y = e; for the simple
kernel at e = 10, L / 3 = -0.0258, which is exactly the number returned. The code is unchanged; the line is corrected to:
**g / g_N at e = 10, x = 0.001 equals nu(10) (1 + L(10) / 3) to 0.2 %** (x lowered so the next order is negligible), keeping
the other K1 lines. Numbers seen: K0 PASS (0 difference), K1 e = 0 PASS, deficits <= 0 PASS, the -0.0258 above, and the
sample sizes (A 82 / 73, C 102 / 88, K 130 / 115, canonical and alt equal). No outer residual against environment was formed
or printed.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D3 (after the first forecast run; before any data run; the forecast output was not committed)

**What was seen.** The first forecast (code 672f56e26e, frozen design) gave, per footing / sample: P1's predicted deficits
for Chae's fields mean -0.002 dex, sd 0.006 dex; b_pred -0.008 to -0.010 per dex of log e_N; the Z distribution sd 0.06-0.12;
F1 separations S of -0.1 to -0.25 (samples A and C) and -1.2 to -1.5 (sample K, local proxy); direct-comparison S 0.5-1.2
(A, C) and 3.4-3.8 (K). **K2 FAILED** in samples A and C (Z mean +0.008 to +0.043, against a line of about 0.006-0.011), so
K3 and K4 failed with it (they compared the F1 / tide-plant means with the planted sizes without removing the Z offset).
No data slope was formed.

**Cause.** Permuting U within tertiles of log D keeps the tertile-level mean of U, and the real residuals carry a
tertile-level structure that the linear log D covariate does not absorb; the permutation null is then not centred on zero.
In the direct comparison, a further offset is expected and real: delta_i(permuted U) still scales with each galaxy's own
internal acceleration, and the residuals correlate with internal acceleration, so the no-effect expectation of s is not 0.

**Changes (all forecast and data runs from here):**
1. The permutation (Z, F1, F2, F3, tide plant, and the data run's permutation null) is a **free joint permutation** of the
   rows (U, error, noclu, T) over the whole sample (D1's joint U-T permutation kept; the log-D tertiles dropped). log D stays in
   the design.
2. **K3** reads the paired difference: |mean(b_F1 - b_0) - b_pred| <= max(0.10 |b_pred|, 3 sd(b_F1 - b_0) / sqrt(R)).
   **K4** likewise: |mean(c_T,plant - c_T,0) - beta_T / sd(T)| <= 0.10 beta_T / sd(T).
3. **Words** take the no-effect expectation from the forecast: z0 = (b - mean b_0) / sigma_b and z1 = (b - mean b_F1) / sigma_b;
   the sign test compares sign(b - mean b_0) with sign(mean b_F1 - mean b_0). For b, mean b_0 should now be near 0 (K2); for the
   direct comparison the offset mean s_0 is the no-effect line and mean s_F1 the bare-law line. The numeric thresholds are
   unchanged.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## D4 (after the second forecast run, under D3; before any data run; that output was not committed)

**What was seen.** Under D3, K2 and K4 PASS everywhere; K3 PASSES in samples A and C full / A undisturbed and FAILS in C
undisturbed (paired -0.0089 / -0.0090 against b_pred -0.0077 / -0.0078) and in sample K (paired -0.095 to -0.099 against
b_pred -0.051 to -0.054). Separations: A and C |S| 0.09-0.12; K |S| 1.6-1.8; direct comparison A and C 0.29-0.48, K 3.66-4.61.
Tide plants: S_T 0.34-0.41 (A), 1.03-1.17 (K). No data slope was formed.

**Cause.** By linearity of least squares, the paired difference b_F1 - b_0 of a realization is exactly the noise-free slope of
that realization's planted deficits on that realization's design. When U is reassigned between galaxies, the deficit
delta_i(U) (which depends on galaxy i's own internal acceleration) projects differently on the design, so the permuted mean
is not the slope the real galaxies would show. K3 as written compared two different quantities. The slope the data would
show under P1 with the table exact is b_r + b_pred(real design), where b_r is the residuals' own slope (distributed as Z).

**Changes (data run and words):**
1. **b_BL := mean b_0 + b_pred** (b_pred = the noise-free slope of the real galaxies' P1 deficits at their real U on the
   real design), and **S := |b_pred| / sd(b_0)**, read as a magnitude (the frozen "S < 2" was written for a positive plant;
   P1's plant is negative). The permuted F1 / F2 / F3 means stay in the forecast as information on how the slope moves when
   the field is reassigned or diluted.
2. **K3** is the identity check: in every realization |(b_F1 - b_0) - slope(delta(U_perm) on X_perm)| <= 1e-10; the mean
   paired difference beside b_pred(real) is reported as information.
3. The direct comparison is unchanged from D3 (no-effect line mean s_0; bare-law line mean s_0 + 1, which is the F1 mean by
   the same linearity).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
