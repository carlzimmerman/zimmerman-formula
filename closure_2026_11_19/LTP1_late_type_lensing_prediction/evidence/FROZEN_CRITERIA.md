# ILC1 FROZEN CRITERIA: isolated-galaxy lensing, the law against LCDM, head to head (2026-11-19)

Written before any ILC1 script or number exists. SCRATCH lane: the owner's commit freeze (until Gaia DR4, 12-02) holds,
so this file is not committed; it is time-stamped by the file system and its sha256 is printed by the script before
any statistic. Adopts nothing, relabels nothing. Footings never pooled. kappa = 1/2 FITTED; not theory closed.

## Question
On the same KiDS-bright host-free isolated lenses as KO1 (Delta 0.3 dex, W 230 Mpc), over all 15 g_bar bins, does the
data prefer the law or a standard LCDM halo? Each model gets ONE free amplitude (absorbs the stellar-mass and shear
calibration, the record's known 1.6-1.8x inner-level lever), so only the SHAPE across 1e-15 to 5e-12 m/s^2 decides.

## Data (as KO1)
`real_research/data/lensing_rar/`: lr_lenses.npz, cfg110_perlens.npz (WG, WW per lens and bin), cfg96_stack.npz (50
patches). D_k = 4 G sum WG / sum WW. Host-free flag rebuilt with KO1's own scan code (Delta 0.3, W 230; KO1's count
40,667 must be reproduced exactly, else NO VERDICT). W10 (all 181,477) reported beside, not gated.

## Models (each a 3D enclosed-mass profile M(r), projected to Delta Sigma(R) the same way; cell = area-weighted mean of
4 G Delta Sigma over the lens's annulus for that bin, radii from its own Mgal, capped at 3 Mpc physical, as KO1)
- LAW (per footing): g(r) solves g^2/(a0 + g) = G Mgal / r^2; M(r) = g r^2 / G; projected numerically (universal in r/r_M).
  Also reported, not gated: KO1's convention cell (area mean of g_law).
- LCDM: baryons Mgal as a point mass + NFW halo, M200c from an SHMR at the lens z, c200c Dutton & Maccio 2014, plus a
  linear two-halo term b(M) Sigma_lin (Eisenstein-Hu no-wiggle P(k), Om 0.3, Ob 0.048, h 0.7, ns 0.965, sigma8 0.81;
  Tinker 2010 bias). Variant grid (12): SHMR in {Moster 2013, Behroozi 2013} x halo-mass shift {-0.15, 0, +0.15 dex}
  x two-halo weight {0, 1} (isolation suppresses it by an unknown amount; 0 and 1 bracket it).

## Statistic
chi2 of the host-free stack against each model with its best amplitude, full 15x15 jackknife covariance (50 patches,
Hartlap factor (N - p - 2)/(N - 1)). Delta chi2 = chi2_LCDM - chi2_LAW per variant and footing.

## Labels (per footing)
- NO VERDICT: host-free count not reproduced, a known answer fails (below), or cross-shear null |chi2/dof - 1| test
  p < 0.001.
- LAW PREFERRED: Delta chi2 >= 9 for all 12 LCDM variants.
- LCDM PREFERRED: Delta chi2 <= -9 for all 12 variants.
- NOT SEPARATED: otherwise (report the variant range and which variants go which way).
Also report each model's best amplitude (a law amplitude far from 1 is itself informative) and the outer/inner shape
ratio of data vs each model.

## Known answers
KA1 inject WG = WW x (law cell)/(4G) x 1.3 -> law amplitude 1.3, chi2 = 0. KA2 inject the LCDM central variant ->
Delta chi2 <= -9. KA3 the NFW Delta Sigma code reproduces the Wright & Brainerd closed form at 3 radii to 1e-6 and a
point mass gives 4 G Delta Sigma = 4 G M / (pi R^2)... (point-mass check: Delta Sigma = M / (pi R^2)).

## Pre-data estimate (mine, untrusted)
Errors near 0.15 on the outer amplitude; LCDM halos fall off beyond ~300 kpc while the two-halo term fills in, so I
expect NOT SEPARATED, with the law favoured only if two-halo weight 0 is forced.
