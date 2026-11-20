# SLS4 RESULT: measured-redshift neighbours over the northern KiDS strip (scratch, untracked, 2026-11-20)

Criteria `FROZEN_CRITERIA.md` sha256 c6a9833c...; A1 8ccb77f2... (operational: chunk 400 -> 100 lenses after run 1
peaked at 3.79 GB; run 2 identical to run 1 line for line, peak 2.48 GB). Output `sls4.out` a3c11d58....
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Nothing here says the data favour the framework. Sigma x1.25.

## Verdicts (canonical / alt)
**NOT SEPARATED, NOT ROBUST / NOT SEPARATED, NOT ROBUST.** Power gate passed (noise-plant scatter 0.397 / 0.396 <= 0.5).
Primary (ii, completeness-corrected) all-strip weighted-mean s = +0.188 +- 0.524 / +0.184 +- 0.523: -1.55 sigma from 1,
+0.74 from -0.20. Not robust because the mass-matched reweighting moves s to +0.794 / +0.789 (1.16 sigma_primary).
Treatments (i) and (iii) and the RA thirds pass their robustness lines. Checks: KA-HASH, PHOTO NULL a (1.569 / 2.001
exact), photo hosts = hostscan (0 differ), PHOTO NULL b, KA1, MU-PLANT all pass. MU-SWAP is NOT APPLICABLE: G does not
beat L in chi2 at fixed reference (real chi2_G - chi2_L = +4.3 / +4.4; swaps -2.0 to -1.4).

## Stage 0
- Merge: DESI matched 418,469, GAMA 176,251, both 142,574. DESI - GAMA: median dz/(1+z) -0.00105 (a frame offset; GKV
  showed the same against G3C), 1.4826 MAD 0.00025, catastrophic > 0.003: 0.27 %, > 0.01: 0.26 %. GAMA is kept where
  both agree; 0.27 % of objects are dropped as disagreements.
- Lenses: strip 90,754; non-edge 88,450; with measured z 60,664; dropped for local completeness c_n < 0.5: 1,852; spec
  lenses 58,812 (early 29,813). Median c_n 0.95, c_a 0.79, c_b 0.82.
- Pool completeness by r (< 17 / 17-18 / 18-19 / 19-19.5 / 19.5-19.8 / 19.8-20): any 0.67 / 0.78 / 0.83 / 0.84 / 0.65 /
  0.47; GAMA 0.24 / 0.30 / 0.36 / 0.37 / 0.26 / 0.04; DESI only 0.43 / 0.48 / 0.47 / 0.47 / 0.39 / 0.43. Lenses 0.72 /
  0.85 / 0.87 / 0.87 / 0.68 / 0.49.
- By RA (r < 19.5): 0.89-0.94 in the GAMA fields, 0.68-0.85 between them, lowest 0.55 at RA 190 and 0.64 at 187.5,
  0.68-0.74 at 225-237.5 (full map in sls4.out).
- Photo-z: lenses bias +0.0013, scatter 0.0211, outliers 4.4 %; neighbours +0.0008, 0.0190, 3.7 %.
- Sorting (early, 15 Mpc): p_H 0.339, c_F 0.017 (8: 0.281 / 0.013; 30: 0.408 / 0.024); late p_H 0.390, c_F 0.028.
  Per RA third, early p_H 0.335 / 0.324 / 0.359, c_F 0.020 / 0.016 / 0.017. As in SLS3: about two thirds of
  photo-hosted lenses have no host within 30 Mpc in measured redshift, uniformly along the strip.

## Stage 1 (lens-only A_L, canonical; spec lenses)
| sorting | early hosted | early free | late hosted | late free |
|---|---|---|---|---|
| photo | 1.45 +- 0.15 (19,273) | 1.83 +- 0.17 (10,540) | 0.86 +- 0.21 | 0.81 +- 0.45 |
| spec 15 Mpc | 1.65 +- 0.25 (6,724) | 1.60 +- 0.13 (23,089) | 0.87 +- 0.32 | 0.85 +- 0.21 |
| spec 8 / 30 | 1.64 / 1.75 | 1.61 / 1.57 | 0.83 / 1.07 | 0.86 / 0.71 |
Thirds, early spec 15 hosted / free: T1 1.93 / 1.55, T2 1.74 / 1.55, T3 1.32 / 1.71. Under measured-redshift sorting
the hosted and host-free early levels are equal (1.65 vs 1.60). The photo-sorted gap (1.45 vs 1.83) is the sorting.
South (SLS3, G23 only, spec 15): hosted 2.30 +- 0.97, free 1.69 +- 0.39.

## Stage 2 (canonical; alt within 0.01 in s)
| treatment | all s | T1 | T2 | T3 | hosted early s | hosted late s |
|---|---|---|---|---|---|---|
| (ii) primary | +0.188 +- 0.524 | +0.89 +- 0.87 | +0.67 +- 1.11 | -1.14 +- 0.70 | +0.338 +- 0.536 | -3.03 +- 2.48 |
| (i) measured only | +0.272 +- 0.657 | +1.19 +- 1.12 | +0.95 +- 1.40 | -1.38 +- 0.91 | +0.443 +- 0.670 | -3.82 +- 3.28 |
| (iii) photo-z kept | +0.246 +- 0.526 | +0.97 +- 0.89 | +0.78 +- 1.09 | -1.12 +- 0.72 | +0.379 +- 0.537 | -3.00 +- 2.65 |
| (ii) mass-matched reweighting | +0.794 +- 0.569 | | | | +0.843 +- 0.578 | -0.67 +- 3.15 |
| W 8 / W 30 (on i) | +0.423 +- 0.780 / +0.239 +- 0.624 | | | | | |
Thirds chi2 3.98 (2 dof, p 0.137).
Primary hosted early: A_L 1.654 +- 0.251, A_G 1.139 +- 0.161, A_T 1.520 +- 0.217 (refs 23,089 host-free early);
chi2 at fixed reference L 9.5, G 8.9, T 5.9. Hosted late: A_L 0.868, A_G 0.588, A_T 0.746; chi2 fixed L 13.6, G 18.5,
T 15.2. T3 hosted early chi2 fixed L 6.2, G 18.1, T 8.9 (G worst there).
PHOTO NULL b (photo sorting, photo neighbours, A_ref 1.514): hosted early s -0.673 +- 0.453 (19,273), vs SLS2 KiDS-N
-0.465 +- 0.140: passes.

## Reading
With measured redshifts over the whole northern strip, the neighbour test cannot separate s = 1 from s = -0.20 (1.55
and 0.74 sigma). Sorting by measured redshift erases the hosted vs host-free level difference that photo-z sorting
showed. The primary s sits between the two readings; the mass-matched reweighting moves it toward 1, and the
eastern third leans negative. In chi2 at fixed reference, G no longer beats L or T on hosted lenses. Any picture where
each galaxy carries its own halo would pass a G test in kind; nothing here is a pass for it.

## Leans on
Redrock redshifts with zwarn = 0 only; DESI target selection and fibre incompleteness (patchy; corrected per lens by a
mass-weighted completeness that assumes missing neighbours sit like measured ones); GAMA selection; ANNz2 photo-z
(sorting audit, treatment iii, lensing arrays); LePhare masses + 0.15 dex; the u-r 2.0 cut; the gas formula; the lensing
arrays' photo-z construction (lens distances and source selection unchanged).

## Not verified
Whether the completeness correction is right for faint neighbours (it scales the term by up to 1 / 0.05). The southern
point remains SLS3's G23 only. The low-completeness threshold (0.5) was not varied.
