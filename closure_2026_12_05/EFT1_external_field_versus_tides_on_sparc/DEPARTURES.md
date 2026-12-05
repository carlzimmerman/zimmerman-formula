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
