# FJD1 (LOW-MASS FABER-JACKSON FROM DESI FASTSPECFIT DISPERSIONS): FROZEN CRITERIA

TEST lane, 2026-11-19. Written before any FastSpecFit dispersion, stellar mass or redshift of any galaxy has been read.
Not committed (owner's commit freeze until Gaia DR4). Adopts nothing, edits no other lane's file or scorecard.

kappa = 1/2 FITTED. Footings canonical a0 = 9.3603e-11, alt a0 = 1.132e-10 m/s^2 (EUC1's values, as EUC5 / EUC5-A3
use them; SQM1 writes the alt as 1.1312e-10, a 0.07 % difference that moves nothing here), graded side by side, never
pooled. Dark sector = cold dark energy; no particle dark matter; the Newton twin is stars alone.

## 0. Question

A 1.5 arcsec DESI fibre samples the inner kiloparsec. For massive galaxies that is at many a0 and the law cannot be told
from Newton (EUC5-A3). For low-mass quiescent galaxies (log M* 9-10.3, BGS bright, z 0.02-0.1) the fibre-scale
acceleration approaches a0. Does the fibre dispersion follow the law's prediction from the stars, or Newton's?

## 1. Model (frozen; code reused unchanged)

EUC5's spherical Jeans machinery (`closure_2026_11_12/EUC5_dynamical_boost/euc5.py`: `sig_of_B`, Sersic stars with
Prugniel-Simien deprojection, constant anisotropy, fibre of radius 0.75 arcsec convolved with Gaussian seeing) and
EUC1's law code (`g_law`: law S headline, law B beside). Newton twin: a0 -> 1e-30. beta = 0 headline; seeing
FWHM 1.1 arcsec headline (0.9 / 1.5 bracket). Cosmology: EUC1's (H0 67.74, Om 0.3089).
The record's isothermal deep-limit form sigma^4 = (4/81) G M a0 is NOT used: the fibre samples the inner region, not
the deep isothermal tail, so the full Jeans projection is the only prediction graded.

## 2. Power gate (run first, on no data; decides whether any data are read)

Grid: log M* in {9.0, 9.5, 10.0, 10.3, 11.0} (Chabrier, h = 0.6774 footing), R_e in {0.8, 1.5, 3.0} kpc, Sersic
n in {1.5, 4}, z in {0.03, 0.05, 0.08}. R_e brackets the mass-size relation of low-mass quiescent galaxies on both sides,
so no single relation is chosen. For each cell: sigma_N (Newton), sigma_law, dlog = log10(sigma_law / sigma_N).

**Floor.** DESI's resolution and FastSpecFit's kernel (50-500 km/s, the 42 km/s template resolution in quadrature)
make dispersions below about 50-60 km/s unreliable; a value at the kernel edge is pinned. Floor frozen at 60 km/s
(bracket 50 km/s). A cell is *resolved* only if sigma_N >= floor: the lower of the two predictions must be measurable,
or a pinned value cannot distinguish them.

**Absolute power.** The known mass-scale trap: FastSpecFit LOGMSTAR runs 0.15-0.30 dex above parametric masses (and
0.25 dex above ECLIPSE), plus the IMF (Chabrier to Salpeter +0.24 dex). Taking only the 0.25 dex mass offset as the
bracket, Newton's sigma moves by 0.125 dex. A resolved cell has absolute power if dlog_S >= 0.125 dex (the
1.108 dispersion scale, 0.045 dex, and the IMF are NOT added: the gate is generous to the lane).

**Slope power (self-calibrated).** Calibrate the mass / IMF / scale offset at log M* 11, where dlog ~ 0, and read the
low-mass cell against it. The record's known additive term (catalogue minus pPXF at z < 0.1: +15.9 km/s in the
median, unexplained, quoted in EUC5-A3's disclosures) makes a spurious slope log10((s_lo + 15.9)/s_lo) -
log10((s_hi + 15.9)/s_hi) between the two sigma_N. A resolved cell has slope power if (dlog_S - dlog_S at log M* 11)
exceeds that spurious slope. (A mass-dependent IMF would add more spurious slope; it is not added: generous again.)

**Word.** If no resolved cell (log M* < 11) at the 60 km/s floor has absolute or slope power on either footing, FJD1
is **NOT EVALUABLE (NO POWER)** and stops: no catalogue file is downloaded and no dispersion is read. The 50 km/s
bracket is reported beside it.

## 3. If the gate passes (frozen now; not run if it fails)

- Data: FastSpecFit Iron v4.0 per-healpix files, `healpix/main/bright/`, the first 100 existing files in ascending
  healpix number from group directory 100 upward; columns extracted, raw files deleted (cap 4 GB, 4 parallel).
- Cuts: BGS_TARGET bright, SPECTYPE GALAXY, ZWARN = 0, DELTACHI2 > 40, z in [0.02, 0.10], VDISP_IVAR > 0, SNR_B >= 3
  (no cut on the dispersion or its fractional error: selecting on the dependent variable biases the median).
- Quiescent: DN4000 > 1.5 (bracket 1.6) and log sSFR (SFR / M*) < -11 /yr.
- Mass: LOGMSTAR + 0.338 dex (h = 0.6774); bins 9.0-9.5, 9.5-10.0, 10.0-10.3, 10.3-10.6 (control), 10.8-11.2 (anchor).
- Size: METADATA carries no Tractor SHAPE_R; R_e per galaxy from FIBERFLUX_R / FLUX_R (Legacy Surveys' model flux in a
  1.5 arcsec fibre in 1 arcsec seeing) inverted for a Sersic n = 4 profile (n = 1.5 bracket).
- Statistic: per bin, median of log10(sigma_obs / sigma_law) and of log10(sigma_obs / sigma_N), 2000-sample bootstrap
  95 % interval, seed 20261119. A bin is graded only if fewer than 20 % of its rows have VDISP < floor + 10 km/s.
- Words per footing (law S): PASSES if the interval on the law residual lies inside +-0.05 dex in every graded bin and
  the Newton twin's does not; STILL FAILS if the law residual's interval excludes zero by more than 0.05 dex in any
  graded bin; NO VERDICT otherwise. FRAGILE (and NO VERDICT) if the word changes under: dispersions divided by 1.108
  (and by 1.06), mass -0.25 dex, n = 1.5 sizes, seeing 0.9 / 1.5, DN4000 cut 1.6, floor 50.
- Mutation twin: a0 -> 1e-30 must move every law residual up; separate outputs.

## 4. Seen before this file (disclosed)

- EUC5-A3's KEPT_LOCAL.md and amendment (the scale 1.108, the +15.9 km/s offset, the 0.25 dex mass offset, the kernel
  50-500 km/s); the metadata column list of one empty BGS bright file (healpix 10000, one row, no value read).
- The power table of section 2 was printed once while writing the script, before this file's gate thresholds were
  written. It shows the expected outcome: the gate is not blind to it. No data value of any galaxy was read.

## 5. Dated note, 2026-11-19, after the power gate ran and before any data were downloaded or read

The gate (section 2) printed POWER = YES, on slope power only: 3 of 30 resolved cells (all log M* 10.3, R_e 3.0 kpc,
n = 1.5, the three redshifts), by margins of +0.010 (canonical) and +0.016 dex (alt) over the additive-offset slope;
no cell has absolute power. As frozen, section 3 runs. Because the power is in the slope only, one statistic is added
here, before any data value is read:

- **Slope reading (graded).** For each graded low bin k (9.0-9.5, 9.5-10.0, 10.0-10.3) and the control 10.3-10.6:
  S_law,k = median log10(sigma_obs/sigma_law) in bin k minus the same in the anchor bin 10.8-11.2; S_N,k likewise for
  Newton. Bootstrap 95 % intervals (bins resampled independently). Per footing:
  SLOPE PASSES if every graded bin's S_law interval lies inside +-0.04 dex and at least one graded bin's S_N interval
  lies wholly above +0.04; SLOPE STILL FAILS if any graded bin's S_law interval lies wholly outside +-0.04; NO VERDICT
  otherwise. FRAGILE (NO VERDICT) if the word changes under section 3's brackets or under the additive term
  (every dispersion lowered by 15.9 km/s before the residuals).
- The absolute words of section 3 stand unchanged and are graded as written.

## 6. Dated note, 2026-11-19, written with the grading script, before any downloaded value was read

Readings of section 3 fixed for the code: "graded bins" are the three low bins (9.0-9.5, 9.5-10.0, 10.0-10.3) that
pass the floor rule and hold at least 20 galaxies; the control (10.3-10.6) and the anchor (10.8-11.2) are reported,
not graded for the absolute word. If no low bin is graded the word is NOT EVALUABLE. "The Newton twin's does not"
means Newton's interval is not inside +-0.05 dex in at least one graded bin. The Newton twin gets the same words
applied to its own residuals. BGS bright = BGS_TARGET bit 1. Fibre-fraction size: Sersic light inside a 0.75 arcsec
radius after 1 arcsec FWHM Gaussian seeing (EUC5's ap_weight), circular, inverted on a grid of R_e 0.05-20 arcsec;
fractions above the grid's maximum are set to 0.05 arcsec. The anchor bin must pass the floor rule and hold at least
20 galaxies, or the slope word is NOT EVALUABLE.
Expansion rule (added while the first 100 files download, ~230 rows each, before any value is read): if any of the
three low bins holds fewer than 100 galaxies after the cuts and the quiescent selection (counted without reading
VDISP), the sample is extended to the first 400 existing files from group 100 upward (same order), once, and graded
on that; a count is all that decides it.
