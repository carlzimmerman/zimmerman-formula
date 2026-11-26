# SB1 FROZEN CRITERIA: the record's self-built Milky Way circular-velocity curve (row P2), pre-data

Commissioned by `prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-25_DR4_SELF_BUILT_CURVE.md` (local db5e9c5bc8).
Written 2026-11-25, before any Gaia DR4 byte exists and before any SB1 code or data file. Committed alone first.
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. Stated first, against interest
- Gaia DR3 with the giants (Ou+24 with Jiao+23) already reads P2's 15-27.5 kpc slope at Z -3.63 / -3.90 against form B
  (RM-v), with a measured decline near -0.32 against form B's sealed -0.148 (canonical) / -0.136 (alt) and the NFW's
  -0.174. SB1 copies Ou+24's method and is expected to inherit that decline.
- SB1 is built by the theory's author's record. It never overrules a published analysis (decision 2026-11-25, section 2).

## 1. Reference: Ou+24 Table 1
Ou, Eilers, Necib & Frebel 2024, MNRAS 528, 693 (arXiv:2303.12838v2), Table 1: 37 bins, R = 6.27-27.31 kpc, with
sigma+ and sigma-. Transcribed from the arXiv PDF text into `ou24_table1.json`; check: the 37 star counts sum to 33,335,
the disc sample Ou+24 section 4 states.

## 2. Data (each download needs the owner's approval with names and sizes)
- APOGEE DR17 `allStarLite-dr17-synspec_rev1.fits` (data.sdss.org, 1.83 GB): APOGEE_ID, ASPCAP log g, [alpha/Fe] (ALPHA_M
  or ASPCAP alpha), VHELIO_AVG and its error, GAIAEDR3_SOURCE_ID, flags.
- APOGEE DR17 `apogee_astroNN-DR17.fits` (data.sdss.org VAC, 647 MB): the spectrophotometric distances (and errors).
- Gaia DR3 astrometry (ra, dec, pmra, pmdec, their errors and pmra_pmdec_corr) by an ADQL join on the source ids
  (gaiadr3.gaia_source), not a bulk download. For the DR4 run: the same columns from Gaia DR4 by the same query.

## 3. Method (Ou+24 sections 2 and 4, Eilers+19 sections 2, 4, 5)
- **Distances: astroNN DR17**, used as published. This is the one place SB1 differs from Ou+24, whose own Hogg+19-style
  parallaxes sit in a journal supplement not openly available. No other distance source may be tried after any
  result of this lane is seen. The DR4 run uses the same astroNN distances (they come from APOGEE spectra) and takes only
  proper motions from Gaia DR4; radial velocities are APOGEE's in both runs.
- **Parent sample:** APOGEE DR17 stars with 0.0 <= log g <= 2.2, a Gaia source id, finite astroNN distance; duplicates
  removed by APOGEE's EXTRATARG/primary flag; STARFLAG/ASPCAPFLAG bad-star bits rejected.
- **Disc sample (Ou+24 section 4, as printed):** [alpha/Fe] < 0.12; |v_z| < 100 km/s; (|z| < 1 kpc or |z|/R < tan 6 deg);
  within +-30 deg of the Sun-Galactic-centre line; R > 6 kpc.
- **Solar parameters (Ou+24):** R0 = 8.178 kpc; z_sun = 0.0208 kpc; (v_x, v_y, v_z)_sun = (5.1, 247.3, 7.8) km/s, written
  in the sign convention Ou+24 uses; the conversion is checked by reproducing the Sun's own velocity from the frame.
- **Estimator (Ou+24 Eq. 5):** v_c^2 = <v_phi^2> - <v_R^2>(1 + dln nu/dln R + dln<v_R^2>/dln R), with nu proportional to
  exp(-R/3 kpc), <v_R^2> fitted as an exponential in R across all bins (Ou finds scale ~25 kpc; SB1 fits its own), the
  cross term <v_R v_z> dropped, moments corrected for the measurement covariance (Eilers+19 Eq. 5).
- **Bins:** 0.5 kpc wide from R = 6 kpc, widened outward until each holds at least 5 stars; each bin's R is the mean R of
  its stars.
- **Errors:** 100 bootstrap resamples; sigma+ and sigma- from the 16th and 84th percentiles.

## 4. The gate (DR3), decided before any DR4 row of the sample is read
Comparison at Ou+24's 37 radii (SB1 interpolated linearly in R between its own bins; bins outside SB1's range count as
missing). With s_i = Ou's sigma+ if SB1 > Ou there, else sigma-, combined in quadrature with SB1's own half-width:
1. chi^2/N <= 1.5 over the bins present;
2. no bin with |SB1 - Ou| / s_i > 3;
3. at least 33 of the 37 radii present;
4. SB1's slope over 15-27.5 kpc (least squares in ln v_c vs ln R over its own bins) within 1 sigma (bootstrap) of the
   same slope computed from Ou's Table 1 by the same fit.
**PASS = all four.** FAIL: SB1 does not count for DR4, the gate is not retuned and no other distance source is tried.

## 5. The DR4 run (only after a PASS is written and hashed)
The same code and cuts with Gaia DR4 proper motions. Output: V_c(R) with errors at the sealed P2 radii, V_c(R0), V(20 kpc),
the 15-22 and 15-27.5 kpc slopes. Scored by MWB1 / CFG553 sections 4-5 as one analysis among the qualifying ones.

## 6. Controls
- **MUTATE:** v_phi of every star multiplied by 1.05 before the moments; the gate must FAIL (bites). If it passes, the gate
  is NOT DIAGNOSTIC and SB1 does not count.
- **K1:** the transcription check of section 1 (sum of N = 33,335).
- **K2:** with the Sun placed at (R0, z_sun), the frame transform returns the input solar velocity to 0.01 km/s.
- A Lean certificate of the gate's PASS rule (section 4) with a twin that must fail.

## 7. Timing
If the gate runs after 2026-12-02: no script and no person reads any Gaia DR4 row for the SB1 sample before the gate's
result is written and hashed; the result file states the time order.
