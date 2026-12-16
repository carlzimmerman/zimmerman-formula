# LSI1 departures from FROZEN_CRITERIA.md

Each written before any number it touches. No shear value had been read when D1-D3 were written.

## D1. Covariance form (section 3)

The frozen text asks for the 50-patch jackknife covariance with the Hartlap factor (50 - p - 2) / 49 on the precision. For
the chi^2 over all graded points p = 48 (D-ABS), so the factor is 0 and the precision is undefined; a 48 x 48 sample
covariance from 50 patches is singular in practice anyway. The frozen line cannot be run as written.

Replacement, the record's own form for this grade (HFG1 / KLG1 primary): C = Corr_B21 (x) sigma_jk sigma_jk^T, with
sigma_jk the 50-patch leave-one-out jackknife sigma of this lane's profile, (n-1)/n factor. The per-group A and its sigma
use the sub-block of C. The full jackknife per-group covariance with Hartlap (50 - n_g - 2) / 49, which is well defined
for a group (n_g <= 12), is run as a fragility row exactly as KLG1's F2. The D-SHAPE chi^2 (36 outer points) uses the same
C with the inner-anchor amplitude treated as fixed.

## D2. Lenses must match a KiDS bright-sample galaxy (section 2)

The model's neighbour term (section 4: "a neighbour recount ... made with the same counting code used for sls1_nb.npz")
takes each lens's index in the KiDS bright pool, to exclude the lens itself, and its KiDS u - r colour, which sets the lens
type (u - r > 2 early) in the model's mass bins. A DESI lens is therefore matched to the nearest KiDS bright-pool galaxy
within 1 arcsec; lenses without a match (or without a finite u - r) are dropped and counted. If two DESI rows match the
same KiDS object, the first by catalogue order is kept. Stellar mass stays DESI's LOGMSTAR and redshift DESI's Z, as frozen.

## D3. Staging inputs (section 3)

KSY1's staging loop reads lr_lenses.npz and draws randoms with seed 20261203. LSI1 swaps the lens file (lsi1_lenses.npz,
whose fields ra, dec, z, chi, Mgal carry the same meaning) and the random seed (20261216, as frozen in section 3), each
replacement asserted to occur exactly once, as KLG1 did for its catalogue. One staging run covers the union of ISO1, ISO2
and PHOTO; each set is a mask on it. Lensing is measured with the spectroscopic z for every set, PHOTO included: the
twin changes which lenses are selected, not their distances, as in Li et al.'s reverse experiment.

K0 is run as: the same loop, with lr_lenses.npz and seed 20261203 (so KLG1's exact inputs), reproduces
klg1_perlens_LEGACY.npz's WGt, WGx, WW on every HF230 lens to relative 1e-9 (per lens, stricter than the frozen summed
check).

## D4. Patches and a redshift clip (sections 2-3), found by the first lens-build run (no shear read)

- Every DESI lens in the KiDS footprint lies north of dec -15 (DESI DR1 does not reach KiDS-South), and KSY1 / agentK's
  patch rule takes RA quantiles separately north and south, so it fails on an empty south. When lenses lie in one region
  only, the same RA-quantile rule is applied to that region (50 patches); randoms take the same edges, clipped. With
  lenses in both regions (K0) the original code runs unchanged.
- The PHOTO twin's noisy redshift can fall at or below 0, which made the veto radius undefined for a few lenses; the
  angular-diameter distance in the veto clips z at 0.01.
- The first run's counts (before this fix; only the PHOTO set can change): candidates 89,744; guard drops 18,847; 1-Mpc
  veto 45,790; 2-Mpc 21,421. Of 42,505 lenses in any set, 21,062 match a KiDS bright-pool galaxy within 1 arcsec (D2).
  The unmatched ones lie more than an arcminute from any KiDS bright galaxy (outside its coverage, inside the coarse
  0.5-degree footprint cells), so the scout's 50,091 overstated the usable overlap. ISO1: 13,868 lenses; ISO2: 4,964;
  PHOTO: 17,406.
