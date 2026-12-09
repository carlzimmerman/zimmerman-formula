# RAW10 FROZEN CRITERIA: G10c rebuilt from raw spectra and raw images with our own steps (2026-12-09)

Lane RAW10. Carl typed "Yes, GO on downloads" for this lane. Frozen and committed BEFORE any download of the data
used here and before any code that reads it; any later change is a numbered DEPARTURE in `RESULT.md`. Not blind: the
author knows the record's G10c numbers (AGC 114905 -0.727 / -0.765; HUD median -0.647 / -0.686; HCR1 corner -0.422 /
-0.459). Adopts nothing; changes no gate word (that is Carl's decision). Footings never pooled: a0 canonical
9.3603e-11, alt 1.1312e-10 m s^-2. Law nu(y) = 1/2 + sqrt(1/4 + 1/y). kappa = 1/2 and 5.41 FITTED.

## 0. What exists in public archives (checked 2026-12-09, before this file)

| item | what is served | use here |
|---|---|---|
| ALFALFA alpha.100 1-D HI spectra | NED, `spc1/2018/2018ApJ...861...49H/<NN>/AGC_<agc>:S:HI:hgk2018.fits.gz`, 1024 channels, ~5.3 km/s steps, 11 km/s resolution, heliocentric, baseline already subtracted (the subtracted polynomial is a column) | YES: lowest public level of the ALFALFA data (drift-scan data are not public) |
| DESI Legacy Surveys DR10 g, r, z coadds | legacysurvey.org `fits-cutout` with `invvar`, `maskbits`; `coadd-psf` | YES: our own axis ratio, radius, magnitudes, colour |
| AGC 114905 reduced cubes | B+C+D cube (Mancera Pina+2022): on request only. VLA C-array cube (Gault+2021): public tar behind a Cloudflare browser challenge, which this lane must not get past automatically | DEFERRED: Carl may download it in a browser; if so, an amendment freezes its use before it is read |
| AGC 114905 raw VLA visibilities | NRAO: 20A-095 B config 8 EBs ~1.04 TB; 17A-210 C 3 EBs ~25 GB, D 2 EBs ~8 GB; no image products | NOT USED: imaging needs CASA / casacore, which the download rules forbid installing, and the B data exceed the 20 GB budget |
| Dust reddening | IRSA DUST service (SFD 1998 with the Schlafly & Finkbeiner 2011 recalibration) | EXTERNAL, same for HUDs and controls |

Format checks while scoping fetched two spectra (AGC 114905, AGC 122966) and one 64 px cutout; their line data
were not measured. They are not reused: the real read fetches afresh into `raw/`.

## 1. Samples

- **HUD set**: the 105 names with `set == HUD` in `closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv`
  (UDP1's R2 rows). Catalogue positions and cz from `real_research/data/alfalfa_huds_leisman2017.tsv` are used
  only to fetch and to centre the search window. A HUD with no NED spectrum, or no DR10 coverage, or whose own
  measurement fails a quality rule below, is dropped and counted. **If fewer than 80 of 105 remain on the central
  chain, the HUD row is NOT EVALUABLE.**
- **AGC 114905**: same image pipeline (optical axis ratio only), plus the spectrum for W50.
- **Symmetry set (Carl 11-13)**: the SPARC galaxies within 1 arcmin of an alpha.100 source
  (`real_research/data/alfalfa_a100_positions.tsv` vs `sparc_positions_merged.json`; 46 found while scoping), cut to
  SPARC Q <= 2 and SPARC i >= 30 deg (UDP1's R5 control cut). These pass G10a. They go through the identical pipeline.

## 2. Our pipeline (each step OURS unless marked)

**S1 spectrum (W50, flux).** Read FLUX (mJy) vs VHELIO. rms from channels outside cz +- 400 km/s (the line window
search: cz +- 250 km/s). Line window: the contiguous run of channels around the peak inside cz +- 250 km/s whose
3-channel boxcar exceeds 1 rms, widened by 2 channels each side. Peak per side: the maximum on each side of the
flux-weighted centre. W50: walking inward from each window edge, the first crossing of 50 % of that side's peak,
linearly interpolated. Integrated flux S = sum over the window x channel width (Jy km/s). Instrumental and
turbulent widening: not removed by a formula; the conversion factor K below is calibrated on our own planted
mock profiles (K1) and swept. Quality rule: peak / rms >= 4 and the window not touching cz +- 250 km/s.

**S2 image (axis ratio, radius, magnitudes).** DR10 cutout in g, r, z with invvar and maskbits; size framed from the
catalogue radius (8 r_h each side; 200-800 px at 0.262"/px, coarser pixels if 800 is not enough; framing only).
- Background: sigma-clipped (3 sigma, 5 passes) median of the outer 15 % border of the r image, subtracted per band.
  The survey's own sky subtraction is EXTERNAL and is the same for HUDs and controls.
- Masks: maskbits BRIGHT, MEDIUM, GALAXY-ignored, SATUR, BAILOUT set pixels; other sources = connected regions above
  5 sigma in the 1.5 px Gaussian-smoothed r image that do not include the central pixel, dilated by 3 px; compact
  knots inside the target = pixels > 5 sigma above a 15 px median filter, dilated by 2 px. Masked pixels are filled by
  the target's own elliptical-annulus median.
- Shape: intensity-weighted second moments of the 2 px Gaussian-smoothed r + g sum, clipped at zero, inside an
  ellipse of semi-major 2 a_h, iterated (centre, q, PA, a_h) to convergence (10 passes or change < 1 %). PSF second
  moment from `coadd-psf` (r) subtracted from the diagonal before q is formed. sigma_q = half the full spread of q
  over {g, r, z single bands} x {aperture 1.5, 2, 3 a_h}, floor 0.03.
- Photometry: curve of growth in our ellipses out to 4 a_h; total flux = the mean of the 3-4 a_h plateau;
  a_h = half-light semi-major axis (the disc-plane radius). Magnitudes m = 22.5 - 2.5 log10(nanomaggies), minus
  A_g = 3.214 E(B-V), A_r = 2.165 E(B-V) (DECam coefficients; E(B-V) EXTERNAL from IRSA, recalibrated SFD).
- Quality rule: total r flux S/N >= 10 and q defined.

**S3 distance.** v_CMB from v_hel (our own S1 flux-weighted centre) with the CMB dipole 369.82 km/s toward
(l, b) = (264.021, 48.253); D = v_CMB / H0, central H0 = 70, swept 67 / 74.

**S4 masses.** M_HI = 2.356e5 D^2 S (Msun); M_gas = 1.33 M_HI. L_r from our own r magnitude (M_sun,r 4.65);
M* = 0.77 L_r (UDP1's ratio, ASSUMED), swept x0.5 / x2. M_b = M* + M_gas.

**S5 inclination.** cos^2 i = (q^2 - q0^2) / (1 - q0^2), central q0 = 0.30, swept 0.20 / 0.40 / 0.50; i = 90 deg if
q <= q0; floor i >= 10 deg (stated, applies to any draw).

**S6 residual.** R = 3 a_h (kpc, our D). V = K W50 / (2 sin i), central K = 1.00 (HIW1 / Wave 3: turbulence and
asymmetric drift cancel at the median), swept 0.95 / 1.10. g_obs = V^2 / R; g_N = G M_b / R^2;
Delta = log10(g_obs / (g_N nu(g_N / a0))). Point mass, as UDP1.

**Statistic.** Class median of Delta; 95 % interval from 4000 bootstrap draws (seed 20261209), each draw resampling
galaxies AND redrawing every q from N(q, sigma_q) clipped to [0.05, 1].

## 3. Words (per footing, never pooled)

HUD row, line -0.10 dex (HCR1's line):
- **REACHES THE LINE**: central chain upper 95 % end >= -0.10.
- **STANDS**: central upper end < -0.10 AND every single-element sweep end (q0, H0, M/L, K) also < -0.10.
- **STANDS AT CENTRAL**: central < -0.10 but some single sweep end reaches.
- **NOT EVALUABLE**: fewer than 80 usable HUDs, or a control below fails.

Symmetry gate (applied before any HUD word is read as credible): S_pipe = median Delta of the symmetry set through the
same chain; S_ref = median of the same galaxies' own SPARC Delta at their last measured point (SPARC rotmod, M/L_disc
0.5, M/L_bul 0.7). The pipeline is **UNBIASED** if |S_pipe - S_ref| <= 0.15 dex; otherwise **PIPELINE-BIASED**, and the
HUD word is reported with the differential D = median_HUD - S_pipe beside it and reads NOT EVALUABLE for a rescue
(a REACHES under a biased pipeline is not a rescue). Fewer than 12 usable symmetry galaxies: symmetry NOT EVALUABLE,
same consequence.

AGC 114905 (optical): i_opt from our q with q0 swept 0.2-0.5; RTG10's outer-ring Delta recomputed at i_opt (all other
inputs as RTG10, EXTERNAL). REACHES THE LINE if Delta(i_opt) >= -0.10 at central q0 0.30 inside +-1 sigma_q;
STANDS otherwise. Its HI-morphology inclination (31 +- 2) is the record's; if i_opt and 31 differ by > 2 sigma
combined the difference is reported, not resolved. Cube kinematics: DEFERRED (section 0).

## 4. Controls (all must pass, else NOT EVALUABLE)

- **K0 twin**: the chain fed with Leisman's values (W50, rh, gMAG, Ag, default g-r 0.35, Dist, logMHI, i 60) instead of
  ours reproduces UDP1's -0.6982 (canonical) within 0.002.
- **K1 planted law (spectra and images)**: for 30 HUDs (seeded draw), plant a law-obeying galaxy: our own M_b, a_h,
  random-orientation i (q0 0.30), flat V_f = law speed at 3 a_h, exponential HI ring profile with turbulence 6 km/s,
  convolved to 11 km/s and sampled like the real spectrum, plus Gaussian noise at that spectrum's own rms; an
  exponential disc image with the planted q and a_h, PSF-convolved, added at the object's own total flux into a blank
  region of the same cutout. Run S1-S6. K is defined as the planted-sample median of 2 V_f sin i / W50_meas;
  **pass**: with K applied the planted median |Delta| <= 0.05 and the planted 95 % interval contains 0, and q is
  recovered with median |q_rec - q_true| <= 0.07. The calibrated K replaces 1.00 as central only if it differs by more
  than 0.03 (recorded in RESULT either way).
- **K2 mutant**: the same 30 planted with Newton (nu = 1) speeds and graded with the law must read STANDS
  (upper end < -0.10); the planted-law set must read REACHES. Both, or the grader is blind.
- **K3 SI by hand** for one HUD row, independent of the module.
- **K4 symmetry** as section 3.

## 5. Limits stated now

The ALFALFA spectra are survey-reduced (baselined); the drift-scan data are not public. Extinction and the survey's
sky subtraction are EXTERNAL and common to both sides. The width estimator axis is not re-opened (Wave 3, 5d614090f0);
K is only calibrated and swept. Budget: downloads expected under 2 GB; any file over 5 GB or a total over 20 GB stops
the lane for a report to the opening session. Raw data live in the git-ignored `raw/`, are read with `python3 -I` by
scripts kept outside `raw/`, and are never committed.
