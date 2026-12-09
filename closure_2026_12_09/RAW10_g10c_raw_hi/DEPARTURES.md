# RAW10 departures from FROZEN_CRITERIA.md

No grade number (no Delta, median or word for any real object) had been printed or seen when any of these was made.

- **D1 (before any real read; planted smoke test).** `fill_masked`: an elliptical annulus with fewer than 6 unmasked
  pixels keeps its own pixels instead of being set to 0. The frozen "compact knot" rule flagged the smooth cusp of a
  bright, compact planted disc, and the fill then erased its centre: recovered flux 22 of 50, q 0.43 vs 0.40. After
  the fix the flux was 45 of 50 and q 0.28 vs 0.40; that compact, high-surface-brightness case stays poor, while the
  HUD-like cases (q 0.3-0.9, a_h 15-30 px) recover q to within 0.02.
- **D2 (in the code before its first run).** The K1 planted images go into a frame of Gaussian noise drawn from the
  cutout's own inverse variance, plus the cutout's own PSF. They do not go into "a blank region of the same cutout":
  the 16 r framing leaves no target-free region wide enough for apertures of 4 a_h. Real crowding is therefore not in
  K1.
- **D3 (crash fix, during the measurement stage of the first run).** AGC 174593 has no DR10 coverage. The coadd-PSF
  request returned a 19-byte text answer ("no CCDs overlapping") instead of FITS, and the first run stopped with a
  FITS error while measuring objects; 47 of 146 objects had been measured, and no Delta had been computed. The code
  now records such an object as `img: no DR10 PSF (no CCDs overlapping)` and drops it. Section 1 of the criteria
  already covers this ("a HUD with ... no DR10 coverage ... is dropped and counted"), so the sample rule is unchanged;
  only the crash handling is new.
- **Fetch fixes (no effect on any rule).** NED does not resolve "AGC n" for UGC-numbered galaxies, and NED names
  their a100 files `UGC_`, `NGC_` and so on rather than `AGC_`. The fetch now asks NED for "UGC n" when n < 13000 and
  accepts any prefix on the `hgk2018.fits.gz` file. Three passes in all; the manifests are under `raw/`.
- **D4 (measurement stage of the second run; no Delta computed yet).** For 23 SPARC symmetry cutouts the frame needed
  a pixel scale of 0.569"/px or coarser, and at those scales the service returned the image without inverse variance
  or mask bits (every cutout at 0.507"/px or finer has both). Dropping them would have left fewer than 12 symmetry galaxies. For these cutouts the
  variance is uniform per band, from the robust std of the outer 15 % border, and no survey mask bits are used (our
  own source and knot masks still run). NGC7331's cutout is all zeros (no coverage) and is dropped. No HUD cutout is
  affected: every HUD frame (93 at 0.262"/px, 12 at 0.266-0.42"/px) and AGC 114905's frame (0.277"/px) carry inverse
  variance and mask bits.
