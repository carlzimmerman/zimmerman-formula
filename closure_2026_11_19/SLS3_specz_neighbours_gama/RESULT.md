# SLS3 RESULT: neighbours with measured redshifts in the GAMA fields (scratch, untracked, 2026-11-20)

Criteria `FROZEN_CRITERIA.md` sha256 f8a71e96...; A1 02436dc8... (photo null on all W10 by KiDS region; written before
any script). Output `sls3.out` b27cc4cb.... kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Nothing here says
the data favour the framework. Sigma x1.25. Peak resident memory 2.31 GB.

## Verdicts (canonical / alt)
- Regional split: **NO POWER / NO POWER** (stage 1 precondition fails: on the 22,210 spec lenses the opposite-sign
  pattern is present in sign but at 1.3 / 1.2 sigma).
- Stage 0 (no shear): sorting **DOES NOT EXPLAIN** the split by the frozen line: N and S sort alike.
- s with 3D neighbours: **NO POWER / NO POWER** (power gate: noise-plant scatter 0.593 / 0.592 > 0.5). Ungraded value
  all +0.954 +- 0.683 / +0.948 +- 0.682.
All checks pass: KA0 (per-field counts and photo-sorted early counts exact), PHOTO NULL (1.569 / 2.139 / 2.001 / 1.611
exact), photo hosts = hostscan flags (0 differ), KA1, MU-SWAP, MU-PLANT.

## Stage 0 (early lenses, W 15 Mpc unless stated)
| | N (G09+G12+G15) | S (G23) |
|---|---|---|
| lens photo-z bias / scatter / outliers | +0.0001 / 0.0196 / 0.035 (18,592) | +0.0017 / 0.0185 / 0.039 (3,618) |
| neighbour photo-z bias / scatter / outliers | -0.0003 / 0.0177 / 0.030 | +0.0024 / 0.0168 / 0.032 |
| photo-host pairs with both z: purity at 8 / 15 / 30 Mpc | 0.147 / 0.191 / 0.241 (18,113) | 0.147 / 0.190 / 0.244 (2,932) |
| p_H = P(spec-hosted given photo-hosted) 8 / 15 / 30 | 0.283 / 0.338 / 0.405 (6,345) | 0.254 / 0.304 / 0.363 (1,171) |
| c_F = P(spec-hosted given photo-free) 8 / 15 / 30 | 0.011 / 0.013 / 0.020 (3,572) | 0.005 / 0.007 / 0.009 (877) |
| hosts r < 19.0 only (W 15) p_H / c_F | 0.241 / 0.007 | 0.223 / 0.005 |
| spec completeness of pool, r < 17 / 17-18 / 18-19 / 19-19.5 / 19.5-19.8 / 19.8-20 | 0.73 / 0.88 / 0.94 / 0.93 / 0.66 / 0.10 | 0.84 / 0.91 / 0.93 / 0.85 / 0.36 / 0.08 |
Line: c_F(N) - c_F(S) +0.006 +- 0.003, p_H(N) - p_H(S) +0.034 +- 0.015 (wrong sign, small): DOES NOT EXPLAIN.
Fields G09 / G12 / G15 / G23 are alike (purity at 15 Mpc 0.186 / 0.186 / 0.200 / 0.190). G09 G3C vs GKV: G3C objects
are 100 % in GKV at every r; GKV objects are in G3C at 99 % to r 19.5, 93 % at 19.5-19.8, 58 % at 19.8-20; median
dz (GKV - G3C) -0.00126, |dz| > 0.01 in 0.03 %.
Finding: the photo-z host rule (W 230) is mostly projection in both regions: about 81 % of photo-host pairs are not
within 15 Mpc in measured redshift, and only a third of photo-hosted early lenses have a real host. That holds equally
North and South.

## Stage 1 (lens-only A_L, canonical; spec lenses; early)
| sorting | hosted N | hosted S | hosted N - S | free N | free S | free N - S |
|---|---|---|---|---|---|---|
| photo | 1.38 +- 0.23 (6,345) | 2.15 +- 0.54 (1,171) | -0.77 +- 0.59 | 2.20 +- 0.26 (3,572) | 1.41 +- 0.61 (877) | +0.79 +- 0.66 |
| spec 15 Mpc | 1.67 +- 0.40 (2,192) | 2.30 +- 0.97 (362) | -0.63 +- 1.05 | 1.75 +- 0.19 (7,725) | 1.69 +- 0.39 (1,686) | +0.07 +- 0.44 |
| spec 8 | | | -0.40 +- 1.15 | | | +0.03 +- 0.44 |
| spec 30 | | | -0.50 +- 1.10 | | | +0.05 +- 0.45 |
(Whole-KiDS before, lead: hosted -0.57, free +0.39.) The free-class N - S difference shrinks from +0.79 to +0.07 under spec
sorting and the hosted one hardly moves, but every number is within 1.3 sigma of 0: no power. Per field (photo / spec15,
hosted | free): G09 1.06 | 2.05 -> 1.38 | 1.51; G12 1.52 | 2.36 -> 1.92 | 1.88; G15 1.53 | 2.17 -> 1.67 | 1.85; G23
2.15 | 1.41 -> 2.30 | 1.69. Under spec sorting all early: hosted 1.76 +- 0.37, free 1.74 +- 0.17 (lens-only levels equal).

## Stage 2 (canonical; ungraded, gate failed; D bracket, W 15)
| region | class | N (ref) | A_L | A_G | A_T | s |
|---|---|---|---|---|---|---|
| N | hosted early | 2,192 (7,725) | 1.67 +- 0.40 | 1.41 +- 0.27 | 1.63 +- 0.36 | +1.49 +- 0.72 |
| N | hosted late | 3,036 (5,639) | 0.94 +- 0.59 | 0.71 +- 0.51 | 0.84 +- 0.56 | -1.99 +- 4.05 |
| S | hosted early | 362 (1,686) | 2.30 +- 0.97 | 1.44 +- 0.71 | 2.00 +- 0.87 | -1.11 +- 2.74 |
| S | hosted late | 475 (1,095) | 0.17 +- 1.30 | -0.06 +- 1.12 | 0.08 +- 1.22 | -9.1 +- 6.3 |
| all | hosted early | 2,554 (9,411) | 1.76 +- 0.37 | 1.40 +- 0.26 | 1.68 +- 0.33 | +1.17 +- 0.70 |
| all | hosted late | 3,511 (6,734) | 0.83 +- 0.54 | 0.60 +- 0.47 | 0.73 +- 0.51 | -3.6 +- 3.2 |
Weighted-mean s: N +1.39 +- 0.71, S -2.40 +- 2.51, all +0.95 +- 0.68 (alt identical to 0.01). Per field: G09 +1.03 +-
1.30, G12 +2.07 +- 1.64, G15 +0.68 +- 1.18, G23 -2.40 +- 2.51. chi2 at fixed A_ref, all hosted early: L 18.0, G 7.2,
T 13.6 (G - L -10.8). Side rows (all): photo-only neighbours kept +0.79 +- 0.55; W 8 +1.21 +- 0.83; W 30 +0.88 +- 0.65;
GKV neighbour masses +0.91 +- 0.65. MU-SWAP real -7.7 vs swaps -6.6 to -5.7.

## Leans on
ANNz2 photo-z (stage-0 rates), GAMA target selection and redshift completeness (G3C r < 19.8 good z; GKV G23 the
stellar-mass sample, no quality flag, shallower: 36 % at r 19.5-19.8), LePhare masses + 0.15 (host rule and all
neighbour masses; GKV only as a side row), the u-r 2.0 cut, the gas formula, spec windows as the 3D placement. The
in-field covariance is the full-W10 type covariance scaled by weight, and sigma takes the larger of that and a 1-degree
strip jackknife.

## Not verified
Whether the whole-KiDS N / S split is a sorting effect cannot be settled in these fields (no power). Stage 0 says the
photo-z sorting is equally impure North and South, so a sorting-quality difference does not explain it. The lensing arrays keep their
photo-z construction (lens distance and source selection).
