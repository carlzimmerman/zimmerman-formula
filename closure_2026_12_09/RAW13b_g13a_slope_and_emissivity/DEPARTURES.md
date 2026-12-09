# RAW13b departures from FROZEN_CRITERIA.md

**D1, no eROSITA PSF file on disk, so the frozen analytic King profile is used.** Declared in the criteria and checked again
before the fit. No PSF calibration file is in RAW13's `raw/` data, in the DR1 source-product tarball (TM0 ARF, RMF and
spectra only), in `real_research/data` or in `_external_data`. The lane had no network for the fit, so it did not fetch
one. The model uses the frozen survey-averaged King profile at every off-axis angle: r_c 8.66 arcsec (HEW 30 arcsec),
index -1.5, truncated at 5 arcmin. The real eROSITA PSF grows off-axis, but survey scanning averages it, so a single
profile is the survey-averaged one. The same PSF is used in the plant generator and in the fit.

**D2, the point-source background is the median of 8 sectors.** Written before any fit number was seen. The criteria
say "median over the annulus". A per-pixel median of the 1-3 arcmin annulus is 0 at eRASS1 depth: about 0.002 counts
per 4-arcsec pixel. That would make every 6-count peak "significant" against a zero background. The code therefore
takes the median of the surface densities of 8 equal 45-degree sectors of the annulus, which is still robust against one
bright neighbour. At these backgrounds (about 0.1 expected counts in 15 arcsec), the N15 >= 6 floor is what binds, not
the P < 1e-6 line. Detection runs at local maxima of N15 (7 x 7 pixels), with duplicates within 15 arcsec merged.

**D3, a faster mask with the same rule.** Written before any fit number was seen. The first 176 profiles used a loop
over sources. The rest use a nearest-source tree query, which applies the same rule: a pixel or event is masked if it
lies within the mask radius of any source. A unit test gives identical distances to 1e-14 deg. The run was stopped and
restarted from the per-target files, which are kept; nothing else changed.

**D4, the DR1 mask variant is stored at 1 arcmin only.** That is RAW13's primary radius. The sweep item "mask DR1" is
that variant. The 0 / 0.5 / 1.5 arcmin items use the own detections.

**D5, the K1 slope plant fails again. Written after the fit results were seen, and disclosed as such.**

- As frozen, the s 2.777 plant gives a median s of 4.425 over 5 realisations, with a median sigma of 0.652. That is
  2.5 sigma off. The other three plants pass:
  - the s 2.000 plant: median s 2.500, sigma 0.582, within 1 sigma;
  - the level plant: d +0.096 against +0.100;
  - K2.
  MUTATE bites. So **K1 FAILS and the frozen word is NOT EVALUABLE.**
- A post-result diagnostic (`raw13b_k1diag.py` and `.out`, not frozen) shows what RAW13b did fix and what it did not:
  - **Fixed.** RAW13's inner excess at the random positions is gone. The null stack reads 0.957 / 1.012 / 1.001 in the
    first three annuli, against RAW13's 1.377 / 1.089 / 1.015. Own detection and the 60-arcmin rule did that.
  - **Not fixed.** From R500 outward the null stack still wanders by about 1 % (0.982 at 0.85-1.15 Mpc, 0.990 at 2.06-3 Mpc).
    The planted s 2.777 gas is 1.5 % of the counts at 1.42-2.06 Mpc, 0.26 % at 2.06-3 Mpc and 0.05 % at 3-4 Mpc.
  - Expected plant counts on the real backgrounds still give s 4.0 for a true 2.777; on a flat background, s 2.825.
  - So the outer slope of an s 2.777 profile is below the eRASS1 background systematics in this stack. That is a depth
    limit, not a PSF or masking one. A true s 2.0 profile, with more gas outside, is recovered.
- The single PSF (D1) matters little for the slope. Without it, M3 s is 2.600 +- 0.482, against 2.850 +- 0.646 with it.
  The diagnostic run is not graded.

**D6, X-COP A1644 has no counts in its fit annuli** (the cluster lies off its nearest tile's exposure). It still enters
the 5-cluster median as RAW13's code had it, at d -0.586 on zero counts. Dropping A1644 moves the median d_X by +0.004,
from +0.014 to +0.018 (the median of the other four). Noted, not changed.
