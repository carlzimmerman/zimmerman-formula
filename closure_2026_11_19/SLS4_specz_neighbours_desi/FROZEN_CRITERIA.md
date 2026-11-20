# SLS4 FROZEN CRITERIA: measured-redshift neighbours over the northern KiDS strip (DESI DR1 + GAMA) (2026-11-20)

SCRATCH lane, untracked; owner "Yes, download and run" (no further downloads). Written before any SLS4 script. Footings
canonical / alt graded separately, never pooled. kappa = 1/2 FITTED. Adopts nothing. Cold component = cold dark
energy, never a particle. Never "the data favour the framework". sha256 printed by the script before any statistic.
The method is SLS3's (`../SLS3_specz_neighbours_gama/FROZEN_CRITERIA.md` + A1) except where stated here.

## Seen before freezing
All of SLS1-SLS3 and the lead's relay (stage-0 recheck; the lead's expectation sigma_s 0.39-0.46). Of the new data only
FETCH_LOG.md, the SHA256SUMS header and the first rows of one CSV. No count, rate or amplitude from the strip.

## Data, merge, samples
- Strip: boxes RA 128.5-141.5 and 155-237.5, Dec -4..+3. DESI DR1 files: every per-file sha256 must match SHA256SUMS.txt
  (else stop). GAMA G3CGalv10 (0.002 < Z < 1) in G09 / G12 / G15. Both matched to KiDS-bright by nearest neighbour within
  1 arcsec.
- Merge: where only one exists, use it. Where both exist and |z_DESI - z_GAMA| / (1 + z) < 0.003, keep GAMA (visually
  checked r < 19.8 survey, the record's previous anchor); where they disagree by more, the object has NO measured redshift
  (dropped as a catastrophe). The DESI - GAMA difference, its 1.4826 MAD scatter and the catastrophic rates (> 0.003 and
  > 0.01) are reported.
- Lenses: W10 lenses in the strip boxes; edge rule as SLS3 (R_h circle at photo distance inside its box); spec lenses =
  those with a measured redshift. LOW-COMPLETENESS RULE: per lens, c_n = fraction of pool objects with r < 19.5 inside
  its R_h circle and |dchi_photo| < 230 Mpc that have a measured redshift; lenses with c_n < 0.5 are dropped from stages
  1-2 (counts reported).
- Masses: KiDS LePhare MASS_MED + 0.15 dex with the record's gas formula, as before.

## Stage 0 (no shear)
DESI vs GAMA agreement; measured-z completeness of lenses and of pool neighbours by r (< 17, 17-18, 18-19, 19-19.5,
19.5-19.8, 19.8-20) and by RA bin (the 39 DESI slices of 2.5 degrees) and by DESI only / GAMA only; SLS3's sorting rates
p_H and c_F at 8 / 15 / 30 Mpc, early and late, all strip and per RA third; photo-z quality (bias, scatter, outliers).

## Stage 1
As SLS3 stage 1 (scaled full-W10 covariance, sigma = max(analytic, delete-one 1-degree-RA-strip jackknife) x 1.25),
photo sorting vs spec sorting (W 15; 8 / 30), early and late, all strip and per RA third (thirds = equal numbers of
spec lenses). G23 from SLS3 is quoted as the only southern point (not recomputed).

## Stage 2: s with 3D neighbours
Three neighbour treatments for the per-lens bracket (a) and the group bracket (b) (SLS3 construction; spec window
15 Mpc; backgrounds from 2 partner spec lenses of the same type in the same 5-degree RA bin with |dchi_spec| > 100 Mpc,
or |dchi_photo| > 500 for photo-z neighbours):
 (i) measured-redshift neighbours only;
 (ii) PRIMARY: (i) corrected by the lens's local completeness: the net neighbour term of lens l is divided by c_a(l) for
      bracket (a) and its net neighbour mass by c_b(l) for bracket (b), where c_a = sum over pool objects inside R_h and
      |dchi_photo| < 230 that have a measured z of sqrt(M_b), divided by the same sum over all of them; c_b the same with
      M_b weights;
 (iii) (i) plus pool objects without a measured z kept at photo-z (|dchi_photo| < 230) with SLS2's background.
Why (ii) is primary: (i) is biased low by incompleteness, which varies along the strip (DESI DR1 is patchy) and would
imprint a spurious RA dependence; (iii) reintroduces photo-z projections, which SLS3 showed are about 80 % of photo-z
host pairs; (ii) keeps measured 3D placement and restores the missing neighbour mass on average, assuming the missing
neighbours sit around the lens like the measured ones.
Readings L, G, T (s_T = -0.20); A_ref,X = A_X of the spec host-free class of the same type (all strip, or the same RA
third for per-third numbers); s fitted at fixed A_ref,G per class (spec-hosted early, spec-hosted late), joint strip
jackknife; weighted mean over the two classes. chi2 at fixed A_ref for L, G, T.
POWER GATE (measured before reading s): noise plant (300 draws, scaled covariance x 1.5625, s_p = 0.5, A_ref refitted per
draw) on the primary; scatter of the weighted-mean s > 0.5 -> stage 2 NO POWER (not graded).
Verdict per footing on the all-strip primary weighted mean: OBJECT BY OBJECT (|s - 1| < 2 sigma and |s + 0.20| > 3 sigma)
/ TOTAL FIELD (|s + 0.20| < 2 sigma and |s - 1| > 3 sigma) / NOT SEPARATED / NO POWER.
ROBUSTNESS word: ROBUST only if (a) treatments (i) and (iii) each lie within 2 sigma_primary of (ii); (b) the three RA
thirds' weighted-mean s agree (chi2 about their mean, 2 dof, p >= 0.05); (c) reweighting the hosted classes to the
host-free class's (log M_b 0.2) x (z 0.05) x (u-r 0.3) histogram moves s by at most 1 sigma_primary. Otherwise NOT ROBUST,
naming each failing bracket.

## Mutations and known answers (failure -> that stage NO VERDICT)
- KA-HASH: all 39 DESI files match SHA256SUMS.txt.
- PHOTO NULL a: photo-sorted lens-only amplitudes of all KiDS-N W10 early lenses reproduce the lead's 1.569 (hosted) /
  2.001 (host-free) within 0.05 (canonical); and the photo-z host flags of the strip lenses equal hostscan's.
- PHOTO NULL b: on the strip's spec lenses, photo sorting with photo-z neighbours (SLS2 bracket a, W 230, and its b),
  A_ref,G fixed at SLS2's host-free early level 1.514 / 1.380: the hosted-early s must lie within 2 combined sigma of
  SLS2's KiDS-N hosted-early s (-0.465 +- 0.140 / -0.462 +- 0.140). Failure -> stage 2 NO VERDICT.
- MU-SWAP (matched cells, 10 draws), MU-PLANT (residual about the s fit; noise plant mean within 0.5 sigma of 0.5), KA1
  (offset table vs quadrature), all as SLS3.

## Assumptions to state per number
Redrock redshifts with zwarn = 0 only; DESI target selection and fibre incompleteness; GAMA selection; ANNz2 photo-z;
LePhare masses + 0.15 dex; the lensing arrays' photo-z construction. Machine: memory < 3 GB (peak printed), < 50 MB written.
