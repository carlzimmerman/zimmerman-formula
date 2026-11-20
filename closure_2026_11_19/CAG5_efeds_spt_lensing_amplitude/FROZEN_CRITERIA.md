# CAG5 frozen criteria: does form B's cluster lensing-amplitude gap scale with MASS or REDSHIFT? (eFEDS x HSC groups, SPT x HST high z)

Written 2026-11-19 BEFORE any model-vs-data number was computed (no form B, Newton or LCDM prediction has been evaluated for any
input of this lane). Hash and time in `FROZEN_SHA256.txt`. Amendments go in `AMENDMENTS.md` before the result they affect.
Not blind: ESH1 (+0.22 to +0.25 dex, eRASS1 x HSC, z 0.1-0.6, M500 ~ 3e14), OCS1 (ACT x HSC +0.13 to +0.15) and CAG1's disclosed
inputs are known. kappa = 1/2 and X are FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed.
No scorecard row, no `project_apeiron`, nothing committed. Sibling samples (LoCuSS, CCCP, WtG, HSC-XXL per cluster, CLASH) are not used.

## What was looked at before freezing (disclosed)
- Chiu et al. 2022 (A&A 661 A11, arXiv 2107.05652, ar5iv text): eFEDS x HSC WL-calibrated relations. M_g-M500-z (eq. 70):
  <ln M_g | M500> = ln(1.08 +- 0.13) + ln 1e13 + [1.190 (+0.099 -0.118) + 0.40 (+0.78 -0.70) ln((1+z)/1.35)] ln(M500/M_piv)
  + 0.32 (+0.59 -0.61) ln((1+z)/1.35), M_piv = 1.4e14 h^-1 M_sun (h = 0.7: 2.0e14 M_sun), scatter 0.074; f_ICM ~ 0.053 at the pivot.
  WL bias (eq. 42, R > 0.5 h^-1 Mpc set, eq. 45): ln b_WL = ln 0.903 (+-0.057) - 0.057 (+-0.022) ln(M500 / 2e14 h^-1) - 0.474 (+-0.080) ln((1+z)/1.6);
  R > 0.2 set (eq. 44): 0.896 +- 0.076, -0.055 +- 0.021, -0.426 +- 0.087. Shear fit: NFW, c(M) Diemer & Kravtsov 2015, bins 0.2-3.5 h^-1 Mpc
  physical (ten log bins), fiducial range R > 0.5 h^-1 Mpc. Fiducial cosmology flat, Om 0.3, h 0.7.
- Akino et al. 2022 (arXiv 2111.10080, ar5iv text), Table 1 (HSC-XXL, 136 groups/clusters): ln(M* E(z) / 1e12) = 0.76 + 0.85 ln(M500 E(z) / 1e14)
  (form to be confirmed from their eq. 10-11 at extraction; if the form differs, AMENDMENTS.md before use). Used ONLY as a measured-stars bracket.
- Schrabback et al. 2021 (MNRAS 505 3923, arXiv 2009.07591, ar5iv text): 30 SPT clusters, HST/ACS. Tables 1/2 (z, xi, M500,SZ),
  Table 7 (ACS mosaics, X-ray centres), Table 8 (same, SZ centres), Table 9 (ACS+GMOS single pointing, SZ centres): "biased ML" NFW
  masses M200c, M500c (no mass-bias correction applied), c(M) Diemer & Joyce 2019, fit range 0.5-1.5 Mpc (mosaics), r <~ 0.9 Mpc
  (single pointing). Cosmology flat Om 0.3, h 0.7. Header and the first seven rows of Table 7 were seen.
- Chiu et al. 2018 (MNRAS 478 3072, arXiv 1711.00917, ar5iv text): Table 2, 91 SPT-SZ clusters: R500 [arcmin], M500 (SZ, de Haan 2016),
  M_ICM (Chandra, within R500), M_star, M_b. First four rows seen.
- Hand numbers only (no model): eFEDS f_gas 0.053 at 2e14; Akino M*/M500 ~ 0.02 at 1e14.

## Datasets (graded) and apertures
| id | lensing (independent shear) | gas (measured) | aperture (matched to the shear fit) | role |
|---|---|---|---|---|
| E1 eFEDS x HSC, relation level | Chiu 2022: mean WL-equivalent NFW mass M_WL = b_WL(M500, z) M500 (eq. 45 set), c(M) DK15 | Chiu 2022 eq. 70 M_g(< R500) at the same true M500 | Delta Sigma band average over 0.714-3.05 Mpc physical (= 0.5 h^-1 Mpc to ESH1's outer edge; inside the paper's fit range) | low mass end |
| S1 SPT x HST per cluster | Schrabback 2021 Tables 7 (mosaic, X-ray centre) and 9 (single pointing, SZ centre): M500c biased ML + errors | Chiu 2018 Table 2 M_ICM (< R500,SZ), name match | Delta Sigma band average 0.5-1.5 Mpc (Table 7) / 0.5-0.9 Mpc (Table 9) | high mass, high z |
- E1 cells: M500 in {5e13, 1e14, 2e14, 5e14} M_sun at z = 0.35; z in {0.15, 0.35, 0.6, 0.9} at M500 = 2e14. Primary E1 number = pivot
  cell (2e14, 0.35). Cells with M500 < 5e13 are not graded (sparse in eFEDS's lensing set).
- S1 cluster rule: keep a cluster that is in both Schrabback (Table 7 or 9) and Chiu 2018 Table 2; Table 7 (X-ray centre) is primary
  for mosaic clusters, Table 8 (SZ centre) a bracket. Clusters not matched by name are dropped (listed).
- (c) Further eROSITA/XMM group stacks with lensing and measured gas: none other found within the budget whose sample is not a sibling's
  (HSC-XXL belongs to CAG2). Stated, not chased. eFEDS covers the group end.
- SHAPE: E1's data-side profile is an NFW fit by construction and S1's reaches only 1.5 Mpc, so an anchored outer shape (2-3 Mpc) is
  NOT EVALUABLE on both. Only LEVEL is graded. (Reported descriptively: form B's inner/outer band ratio vs NFW's on E1.)

## Models (same baryon input per object for all)
1. **Form B**: the record's predictor via OCS1's `ocs1_formb.py` (read only), ESH1's `formb_full` body (Delta Sigma, and Newton line).
   Input M_g500 and R500 of the gas aperture (E1: R500 of the true M500; S1: R500 from Chiu 2018 M500,SZ at z, ref. cosmology).
   Stars x (1 + f*), f* cells {0.034, 0.0615}; h cells {0.672, 0.686}; distance conversion as ESH1 (gas x q^2.5, R500 x q, Delta Sigma
   evaluated at q R and multiplied by q). No eRASS1 +0.005 gas offset (eRASS1 catalogue only). Footings canonical and alt both run.
2. **Newton on baryons**: the same baryon profile, no cold share.
3. **LCDM same-rules baryon test**: M500_LCDM = M_b500 / (Y_b x 0.157), Y_b = 0.90 (bracket 0.85-0.95), M_b = gas x (1 + f*);
   NFW with the paper's c(M) (E1 DK15, S1 DJ19), no 2-halo; band-averaged like the data.
4. **LCDM-WL** (paper's own lensing masses): equals the data-side quantity by construction; used only for known-answer checks.

## Statistic
- Band level: L = log10( int DS_data dlnR / int DS_pred dlnR ) over the band (log grid, 40 points).
- E1 data side: DS_NFW(M_WL) with M_WL from eq. 45 at the cell's true M500 (M200c/M500c conversions in colossus, c DK15). sigma_L by
  Monte Carlo (4000 draws, seed 5) over independent Gaussians on A_g, B_g, gamma_g, delta_g (asymmetric errors symmetrised by mean),
  A_WL, B_WL, gamma_WL; form B re-evaluated on a grid of M_g and interpolated (log-log) per draw. Mean-of-log relations (intrinsic scatter
  ignored; stated). Z = L / sigma_L.
- S1 data side: per cluster, the lensing-equivalent mass of each model = the M500c whose NFW (DJ19 c) band-averaged DS equals the model's.
  Sample level (primary) **L_S = log10( sum M_WL,i / sum M_eq,i )**, equal weights (negative ML masses allowed in the sum), sigma by
  bootstrap over clusters (2000 draws, seed 11). Per-cluster ratio r_i = M_WL,i / M_eq,i with sigma_i = sigma_M,i / M_eq,i (asymmetric
  stat. errors averaged, quadrature with the listed +- terms). Subsets: z <= 0.9 and z > 0.9.
- Words (ESH1's rule): sigma_L > 0.12 -> NO VERDICT (no power); |Z| <= 2 -> PASSES; Z > 2 and L >= 0.12 -> STILL FAILS; Z < -2 and
  L <= -0.12 -> FAILS LOW; else NO VERDICT (over 2, offset < 0.12 dex). The word must agree over the four cells (f* x h) and both
  footings, else NO VERDICT (cells disagree).
- **FRAGILE** if any frozen bracket flips the word: (a) measured stars (E1: Akino M*(M500) / M_g as f*; S1: Chiu 2018 M_star / M_ICM as f*),
  (b) gas x 10^{+-0.04}, (c) E1: the R > 0.2 h^-1 Mpc b_WL set (eq. 44); S1: Table 8 SZ centres for mosaic clusters, (d) LCDM only: Y_b ends.

## Trends and the answer lines (frozen)
- E1 mass trend: s_M = dL/dlog10 M500 between 5e13 and 5e14 at z 0.35 (MC, same draws). E1 z trend: s_z = dL/dlog10(1+z) between
  z 0.15 and 0.9 at 2e14. S1: weighted least squares of r_i on log10 M_ICM and on log10(1+z) (bootstrap sigma), reported in dex at the mean.
- Cross-sample fit (secondary; methods differ): points = E1 pivot cell, E1 (5e13, 0.35) cell, S1 z <= 0.9, S1 z > 0.9, ESH1 H-Z three
  z bins (stored L_out, central cell, at their lensing-weighted mean catalogue M500 and z); WLS of L = a + b log10(M/2e14) + c log10((1+z)/1.35),
  diagonal errors (E1 cells' correlation ignored: stated).
- A trend is CALLED when |slope| / sigma > 3, "hinted" at 2-3, else "no trend detected".
- **GAP SCALES WITH MASS**: E1 s_M or the cross-sample b called. Direction stated (negative = the gap grows toward low mass).
- **GAP SCALES WITH REDSHIFT**: E1 s_z, S1 z slope or the cross-sample c called.
- **GAP UNIFORM**: no trend called or hinted, and every graded dataset with power reads STILL FAILS within +-0.10 dex of +0.24.
- **MIXED / NO VERDICT ON TREND** otherwise (named).

## Hand estimate (before running)
Form B inside R500 ~ 5-6 x M_g (1 + f*) (CAG2's estimate). E1 pivot: M_WL / M_formB ~ 0.85 / (0.053 x 5.5 x 1.03) ~ 2.8 -> L ~ +0.4 to +0.5;
with measured stars (f* ~ 0.4 at 2e14) ~ +0.3. S1 (f_ICM ~ 0.10-0.12 of SZ mass, WL biased masses ~ 0.8-0.9 of SZ): L ~ +0.1 to +0.25.
Newton: E1 ~ +1.2, S1 ~ +0.9. LCDM baryon test: E1 ~ +0.25 to +0.3 (groups miss baryons inside R500), S1 ~ 0 to +0.1.
Expect the gap to GROW toward low mass if form B is tied to the measured gas.

## Known-answer checks (frozen)
- KA1 (E1): eq. 70 at the pivot gives f_ICM = M_g / M500 within 0.003 of the paper's 0.053; b_WL(2e14 h^-1, z 0.6) = A_WL.
- KA2 (S1): colossus NFW conversion of each Table 7/9 M200c biased (DJ19 c, z) to M500c reproduces the tabulated M500c within 5 % median.
- KA3 (S1): Chiu 2018 R500 [arcmin] recomputed from its M500 and z (flat Om 0.3, h 0.7, 500 rho_c) within 3 % median.
- KA4 (wrapper): this lane's form B Delta Sigma for ESH1's first H-Z z2 cluster equals OCS1's `formb_profile` exactly (as ESH1's KA3).
- KA5 (LCDM with the paper's masses reproduces its fit): the lensing-equivalent mass recovered from DS_NFW(M500c biased) by this lane's
  inversion returns the input mass within 1 % for every S1 cluster; for E1, L(LCDM-WL) = 0 to 1e-6.
- **MUTATE (must bite, else the affected dataset is NOT EVALUABLE)**: M1 (E1) M_piv read as 1.4e14 M_sun (h dropped) -> pivot-cell L must
  move by >= 0.05 dex. M2 (S1) data band read in h^-1 Mpc (radii / 0.7) for the data side only -> L_S must move by >= 0.05 dex.
  Reported too: M3 (S1) M_ICM permuted among matched clusters (seed 7), change in rms of log r_i (clusters with M_WL > 0).
