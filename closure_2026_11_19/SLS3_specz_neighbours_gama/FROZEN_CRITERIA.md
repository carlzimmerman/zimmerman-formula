# SLS3 FROZEN CRITERIA: neighbours with measured redshifts in the GAMA fields (2026-11-20)

SCRATCH lane, untracked; owner "Yes, download and run" (no further downloads). Written before any SLS3 script output.
Footings canonical / alt graded separately, never pooled. kappa = 1/2 FITTED. Adopts nothing. Cold component = cold dark
energy, never a particle. Never "the data favour the framework". sha256 printed by the script before any statistic.

## Seen before freezing
All of SLS1 and SLS2 (including SLS2's per-region hosted early s: S +1.51 +- 0.25, N -0.47 +- 0.14), the lead's relay
(region amplitudes above; per-field lens counts G09 11,566 / G12 11,667 / G15 11,639 / G23 8,675). Non-lensing checks
run before this file: field boxes G09 RA 129-141 Dec -2..3, G12 174-186 / -3..2, G15 211.5-223.5 / -2..3, G23 339-351 /
-35..-30 reproduce the lead's lens counts exactly; G3CGalv10 has 58,839 / 63,198 / 62,044 rows in the northern boxes,
Rpetro <= 19.80, no Z <= 0.002; GKV G23 file spans RA 338.0-352.0, Dec -35.5..-29.6. No amplitude, rate or pair count.

## Data and anchors
Spectroscopic catalogues: North = G3CGalv10 (Z, 0.002 < Z < 1); South = GKV G23 (redshift, 0 < z < 1), both cut to the
boxes. Matched to KiDS-bright (all rows) by nearest neighbour within 1 arcsec. Masses everywhere: KiDS LePhare MASS_MED +
0.15 dex and the record's gas formula (the lenses' anchor); GKV logmstar is a side row for neighbours in G09 and G23.
Distances: the record's flat Om 0.3, H0 70 comoving distance. Lensing per-lens arrays (WG, WW) are unchanged (their bins
use the lens's KiDS mass; radii are physical and mass-set).
Edge rule: a lens is dropped if its R_h circle (angular, at its photo-z distance) leaves its field box.
Lens sample for stages 1-2: non-edge W10 lenses in the four boxes with a matched spectroscopic redshift ("spec lenses").

## Stage 0: sorting audit (no shear)
Per field and North (G09+G12+G15) vs South (G23), early and late and all:
- photo-z quality for spec lenses and for spec-matched pool neighbours (0.02 < z_p < 0.8): bias median(dz), scatter
  1.4826 MAD(dz), outlier rate |dz| > 0.05, dz = (z_p - z_s) / (1 + z_s).
- photo hosts (SLS2 rule: pool galaxy, log M* >= lens + 0.3, s <= R_h, |dchi_photo| < 230) of spec lenses: pair purity =
  fraction of photo-host pairs with both redshifts measured that lie within |dchi_spec| < 8 / 15 / 30 Mpc.
- spec sorting: a spec lens is spec-hosted(W) if any spec-matched pool galaxy has log M* >= lens + 0.3, s <= R_h (s at the
  lens's spec distance) and |dchi_spec| < W, W = 15 Mpc primary, 8 and 30 brackets. 2 x 2 table photo vs spec sorting:
  p_H = P(spec-hosted | photo-hosted), c_F = P(spec-hosted | photo-host-free).
- spectroscopic completeness of pool objects by r (bins < 17, 17-18, 18-19, 19-19.5, 19.5-19.8, 19.8-20).
- G09 cross-check: G3CGalv10 vs GKV G09 (1 arcsec): fraction of each present in the other by r, median dz and the rate
  |dz| > 0.01 (GKV has no quality column; this measures South's selection on a northern field). Side row: stage-0 rates
  with host candidates restricted to r < 19.0 (a depth both regions reach).
Line, stated now: the sorting differs N vs S "enough to explain" the opposite-sign pattern if, for early lenses at W 15,
c_F(N) - c_F(S) > 0 AND p_H(N) - p_H(S) < 0, each by more than 3 binomial sigma and by at least 0.10 absolute. Otherwise
"does not explain".

## Stage 1: re-sort and re-stack (lens-only, L)
Classes: type x {hosted, host-free} under PHOTO sorting (the null arm: SLS2's rule on these lenses) and under SPEC sorting
(W 15; 8 / 30 brackets), per field, N, S, all. Statistic: bins 1-14; covariance = the full-W10 jackknife covariance of the
same type (50 survey patches), scaled bin by bin by sqrt(W_full,k W_full,l / (W_sub,k W_sub,l)) (W = sum of WW), Hartlap
(50-14-2)/49; sigma_A = max(analytic, delete-one jackknife over 1-degree RA strips inside the fields, 12 per field) x
1.25. N - S differences: independent regions, quadrature.
SORTING ARTEFACT, per footing, for early types (late reported):
- precondition: under photo sorting on the spec lenses the pattern is present: hosted (N - S) and host-free (N - S) of
  opposite signs, each |diff| >= 2 sigma. If absent: NO POWER for this verdict.
- CONFIRMED: under spec sorting both |N - S| < 2 sigma AND each |diff| at most half its photo-sorting value.
- PARTLY: exactly one of the two classes meets that.  NOT CONFIRMED: neither.

## Stage 2: s with 3D neighbours
Per-lens neighbour terms (SLS1 bracket (a), per-pair offset law objects, SLS2 code; bracket (b) per group of type x
spec-class x region x log M_b 0.2 x z 0.1) from spec neighbours: pool galaxies with spec-z, s <= R_h, |dchi_spec| < 15 Mpc;
background = the same count at the sky positions of 2 other spec lenses of the same type and field with |dchi_spec| > 100
Mpc, at the lens's chi and distance. Pool galaxies without a spec-z: bracket D (dropped, primary) and bracket K (kept at
photo-z with |dchi_photo| < 230 and SLS2's background). Readings L, G = L + a, T = L + b - 0.20 (a - b). A_ref,X = A_X of
the spec host-free class of the same type and region. s fitted with A_ref,G fixed (strip jackknife joint); classes:
spec-hosted early, spec-hosted late; per field, N, S, all; weighted mean over the two classes.
POWER GATE (before reading): noise plant (300 draws, scaled covariance x 1.5625, s_p = 0.5) on the "all" region: the
scatter of the weighted-mean s; if > 0.5, stage 2 is NO POWER (not graded).
Verdict per footing on the all-region weighted mean: OBJECT BY OBJECT (|s - 1| < 2 sigma and |s + 0.20| > 3 sigma) /
TOTAL FIELD (|s + 0.20| < 2 sigma and |s - 1| > 3 sigma) / NOT SEPARATED / NO POWER. N and S reported beside.
Side rows: bracket K; W 8 / 30; GKV neighbour masses (G09 + G23); chi2 at fixed A_ref for L, G, T.

## Mutations and known answers (failure -> that stage NO VERDICT)
- KA0: per-field W10 counts reproduce 11,566 / 11,667 / 11,639 / 8,675 and the photo-sorted hosted early counts
  4,043 / 3,830 / 3,957 / 2,676 and host-free early 1,825 / 1,849 / 1,926 / 1,422 (before the edge and spec cuts).
- PHOTO NULL: photo-sorting on all in-box W10 lenses (no spec cut) must give hosted-early N vs S amplitudes within 0.05
  of the lead's 1.569 / 2.139 and host-free early 2.001 / 1.611 (canonical) - same lenses, independent code.
- MU-SWAP: stage-2 per-lens neighbour terms permuted inside (type, log M_b 0.2, z 0.05, u-r 0.3) cells among spec lenses
  (10 draws): real chi2_G - chi2_L (fixed A_ref, two hosted classes) below every swap, else NOT APPLICABLE if not negative.
- MU-PLANT: residual-about-the-s-fit plant s_p = 0.5 recovered within 2 sigma; noise plant mean within 0.5 sigma of 0.5.
- KA1: the offset-law table vs direct quadrature as SLS2 (median < 1e-3, 99th pct < 1e-2).

## Assumptions to state per number
ANNz2 photo-z; GAMA target selection and redshift completeness (G3C: r < 19.8, good z; GKV: the stellar-mass sample, no
quality flag, G23 i < 19.2); LePhare masses + 0.15; u-r 2.0 cut; gas formula; spec-z windows as the 3D placement.
Machine: memory < 3 GB (law cells chunked by lens; peak printed), < 50 MB written.
