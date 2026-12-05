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
