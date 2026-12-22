# HFL4: halo shapes of red galaxies under the peaked window law

Written and committed alone on 2026-12-22, before the solver exists and before any predicted shape under this law. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are fitted.
Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled.

## The law

Taken word for word from `../PKW_peaked_windows/FROZEN_CRITERIA.md` section 1: matter smoothed by a Gaussian of variance s; energy U = -2 pi G Int ds Int d3x rho_s^2 [1 + e(u) w(c)], u = G rho_s sqrt(s)/a0, c = -s Lap(rho_s)/(3 rho_s), w = max(c, 0)^m; e(u) solved so that one point mass gives
g^2/(a0 + g) = g_N; the potential from varying both rho_s and its Laplacian. **m = 3 is the headline, m = 4 stands beside it** (both chosen by hand in that lane), m = 0 is HFL2's S-gauss and serves as a control. No cut at small windows (24 pc or 90 pc makes no difference at 60 kpc and more).
Ordinary matter only, the galaxy alone.

## Known before this freeze (NOT blind)

- Everything in HFL1, HFL2 and HFL3, including HFL3's first numbers for all red galaxies: measured 0.146 +- 0.015; present field 0.047 / 0.051, S-gauss 0.114 / 0.125, S-poisson 0.075 / 0.082, sharp balls 0.140 / 0.154 (canonical / alt).
- A hand calculation of the far, weak-pull limit, done today: the extra density's l = 2 part is K q/r^2 of the round part with K = 5.33 for m = 0 (as certified in HFL2), 2.47 for m = 2, 2.06 for m = 3, 1.77 for m = 4; the present field has between 3 and 4.5.
- So I expect less stretch than the present field gives: all red about 0.03 to 0.06, SHORT.
- PKW's quick look: at the Sun m = 0 pulls too hard toward the disc, m = 3 about right. A weight that spares flat sheets seems to cost halo stretch.

## Method

HFL3's, unchanged: its outer-light numbers F and their ranges, HFL1's galaxies, tilts, estimator, radii, errors and brackets. Only the law is new. Red galaxies only.

## Words

As in HFL2 and HFL3, for each red column and all red galaxies, per footing: ON THE NUMBER |f_obs - f| < 2 e; SHORT f_obs - hi >= 3 e (FRAGILE 2 to 3); TOO FLAT lo - f_obs >= 3 e (FRAGILE 2 to 3); else WITHIN THE BRACKETS, which decides nothing.
Headline: m = 3, all red. A word counts only after a blind repeat.

## Checks

K1. m = 0 returns HFL2's S-gauss shape signals within 1 per cent at 3 to 25 r_M.
K2. A compact round galaxy gives the galaxy law's round signal within 1 per cent at 4, 10 and 25 r_M, and no stretch.
K3. The far coefficient is 2.06 (m = 3) and 1.77 (m = 4) within 3 per cent.
K4. Halving every grid step moves the shape signal by less than 1 per cent.
K5. The strength function e(u), solved here on its own, agrees with that lane's table within 1 per cent where the halo is made (u from 1e-4 to 10).
Mutations, each must fail: e times 2/3; the part of the potential that comes from varying the Laplacian left out.

## What each answer would mean

- SHORT: like the present field, the peaked law does not make the measured stretch from visible matter. Whatever else sits around red galaxies would have to be stretched along them.
- ON THE NUMBER: one more test passed by that law.
- Either way it does not touch the discs, the Sun or the lenses, which PKW's own lanes grade.
