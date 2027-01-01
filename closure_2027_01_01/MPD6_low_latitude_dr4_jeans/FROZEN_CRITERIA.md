# MPD6 frozen criteria: a Gaia DR4 sample made for the first 400 pc (all latitudes, within 800 pc of the Sun), and our own vertical Jeans measurement of the potential between 100 and 400 pc, against ODF1's flattened cold shape

2027-01-01. Committed alone, before any program of this lane is written, before any row of the new sample is fetched,
and before any position or velocity of it is read. **INFORMATION ONLY.** DR4 is public and the measurer is the
theory's author, so this is not blind data under G16-P and it moves no gate word. G12's density row is not touched.
kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2), never pooled. Cold dark energy, never a particle. Self-built.

This lane tests the option "a low-latitude sample before deciding". MPD3 (KZD1's giants, |b| >= 20 deg) gave
Phi(0.4) - Phi(0.1) = 236.7 +- 13.7 (stat) +- 76.4 (total) km^2/s^2, too loose: its lowest 50-pc slice held 330 stars
and its north and south halves differ by 70.

## 0. What was seen before this page (declared)

- MPD1, MPD2, MPD3 and MPD5 pages and results as committed, in particular MPD3's numbers above, its systematics table
  (north 276.6, south 206.5; z_sun 0 gives 266.0), its mock record (D2 estimator mean bias -0.8 %, +3.5 %, +7.4 %) and
  its traps (KZD1's coarse volume below 0.1 kpc; the two-sech^2 fit misses fast rises). Widmark+2021: 301.8 +- 6.0.
- Feasibility counts only (anonymous ESA TAP, 2027-01-01): the query of section 1 without the join returns 554,390
  rows, 551,050 with a radial velocity; every row but 2 has `ag` and `ebpminrp` (550,806 from ap_xp, 3,578 ap_hot);
  the joined query on the first of the source_id ranges returns 68,144 rows. No position, magnitude, extinction value
  or velocity of any row has been read.

## 1. Data (fetched after this page)

- ESA Gaia archive, anonymous TAP async only (no login), rows stored outside git in
  `_external_data/mpd6_dr4/` (beside the repo), one CSV per source_id range; each range's ADQL, row count and sha256
  logged in the lane (`mpd6_fetch.log`). 24 equal source_id ranges (edges i x 288230376151711744, i = 0..24).
- ADQL (per range):

```
SELECT g.source_id, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.tentative_parallax_bias, g.pmra, g.pmdec,
g.pmra_error, g.pmdec_error, g.pmra_pmdec_corr, g.parallax_pmra_corr, g.parallax_pmdec_corr, g.phot_g_mean_mag, g.bp_rp,
g.ag, g.ebpminrp, g.extinction_origin, g.ruwe, g.radial_velocity, g.radial_velocity_error, g.radial_velocity_origin,
g.rv_renormalised_gof, r.rv_chisq_pvalue, r.rv_nb_stat_transits_robust
FROM gaiadr4.gaia_source AS g LEFT OUTER JOIN gaiadr4.all_source_rvs AS r ON r.source_id = g.source_id
WHERE g.parallax >= 1.2 AND g.parallax_over_error >= 10 AND g.ruwe < 1.4 AND g.bp_rp >= 0.9
AND g.phot_g_mean_mag + 5*LOG10(ABS(g.parallax) + 0.000000001) - 10 BETWEEN -1.5 AND 4.0
AND g.source_id >= {lo} AND g.source_id < {hi}
```

- **K2 (rows):** each range's file has as many rows as a COUNT(*) of the same range, no duplicate source_id, and the
  total equals the total COUNT of the joined query. A range that cannot be fetched after the retries makes the lane
  NOT EVALUABLE (stated with what is missing).

## 2. Tracer, frame, slices

- Corrected parallax w = parallax - tentative_parallax_bias (multiplier 1); d = 1/w, **d <= 0.8 kpc**.
- Extinction: A = `ag`, E = `ebpminrp` (DR4's per-star values; rows with null `ag` are dropped, counted).
  Dereddened M0 = G + 5 log10(w / mas) - 10 - A. **Tracer: -1 <= M0 <= 1, bp_rp - E >= 0.9, A <= 2.5**, ruwe < 1.4,
  parallax_over_error >= 10. A star with M0 <= 1, A <= 2.5 and d <= 0.8 kpc has G <= 13.0 and an observed absolute
  magnitude <= 3.5, inside the query's 4.0 with 0.5 mag to spare for the parallax correction; so the window is
  complete in the volume for A <= 2.5 (stars behind more dust are dropped; their share is printed, and the cap is a
  systematic and is modelled in the dust mock).
- No latitude cut. Frame, folding, error propagation, kinematic sample and its RV-variability veto: KZD1's `prepare`
  and `galactocentric`, imported unchanged (R0 = 8.178, z_sun = 20.8 pc, solar motion (5.1, 247.3, 7.8); single-star
  RVs only, radial_velocity_origin = 'all_source_rvs', veto p < 0.01 and gof > 4 and >= 10 transits), called on the
  tracer rows with its magnitude and latitude cuts opened (they are applied here as above).
- Annulus |R - R0| <= 0.5 kpc (data frame), KZD1's radial-gradient mapping to the annulus centre. Folded in |z|.
- **Slices: edges 0.000, 0.025, ..., 0.800 kpc (32).** Volume per slice: MPD3's fine volume (D1 of MPD3: 1e6 uniform
  points per slice and sign in a box enclosing it) with this lane's cuts (d <= d_max, annulus, z_sun, hemisphere,
  |b| cut when a systematic sets one).
- A slice is valid when V > 0.001 kpc^3, N >= 30 for the density and >= 30 with velocities, and <v_z^2> > 0.

## 3. The estimators

- **Scored (primary): Seg = Phi(0.4) - Phi(0.1)**, MPD3's D2 estimator unchanged in form:
  Seg = -[s2(0.4) - s2(0.1)] - integral_{0.1}^{0.4} s2 d ln nu/dz dz - integral T dz, with s2 = <v_z^2> an even quartic
  over the valid slices with z_mid <= 0.6 kpc (weights 1/error), ln nu a cubic in z over the valid slices with
  0.025 <= z_mid <= 0.475 (weights sqrt(N)), T the tilt term (<v_R v_z> = k z fitted over the s2 slices,
  d ln nu/dR = -1/2.6 kpc^-1, h_sigma = 3.5 kpc).
- **Second line: Full = Phi(0.4) - Phi(0)**, the same with lower limit 0 and ln nu an even polynomial
  (1, z^2, z^4, z^6) over the valid slices with z_mid <= 0.475 (weights sqrt(N)). It gets its own word (section 5),
  printed beside the primary; the lane's headline word is the primary's.
- **Evaluable** only if at least 6 valid slices have z_mid < 0.4 kpc and the lowest valid z_mid is <= 0.05 kpc (the
  sample must reach the plane). Otherwise **NOT EVALUABLE**.

## 4. Errors

- Statistical: bootstrap over stars, 200 resamples (seed 1), standard deviation.
- Systematics, each the absolute shift from the base (the larger of a pair), added in quadrature, for each estimator:
  (a) parallax-bias multiplier 0 and 2; (b) |b| >= 5 deg (volume with the same cut); (c) M0 window [-1, 0] and [0, 1];
  (d) z_sun 0 and 27 pc; (e) fit form: s2 even sextic, and ln nu quadratic (Full: even to z^4); (f) s2 fitted up to
  0.5 and 0.7 kpc; (g) tilt term off; (h) north only and south only; (i) annulus half-width 0.3 kpc; (j) extinction
  scale: A and E times 0.8 and 1.2; (k) extinction cap A <= 1.5; (l) d <= 0.6 kpc; (m) 50-pc slices (MPD3's width).
- Estimator floor: the largest absolute mean bias over the mock families (section 6), times the value, in quadrature.
- A variant that is not evaluable is printed and left out (stated).
sigma_tot = sqrt(stat^2 + sum of systematics^2 + floor^2).

## 5. Model side and words (per footing)

- Model values: MPD3's `mpd3_models.json` (MPD2's program, f = 1, all 25 way-S counts). Smallest ODF1 segment
  341.6 (canonical), 361.1 (alt); smallest ODF1 Phi(0.4) 376.1 (canonical), 397.7 (alt). Baryons alone: segment 211.2
  to 280.8, Phi(0.4) 209 to 308 (printed from the same file).
- n = (smallest ODF1 value - measured) / sigma_tot, for each estimator and footing.
  - **OUR LOW-LATITUDE JEANS MEASUREMENT EXCLUDES THE FLATTENED SHAPE**: n > 3.
  - **ALLOWS**: n < 2. **CANNOT TELL**: otherwise.
  - **NOT EVALUABLE**: section 1's K2 or section 3's reach fails. **NOT SOUND**: a mock family or a sabotage fails
    (numbers still printed).
- Printed beside, information: each measured value against baryons alone on every count (is the measurement below
  stars and gas?), against Widmark+2021 (301.8 +- 6.0, a full Phi(0.4); for the segment, mock A's shape with
  Phi(0.4) = 301.8), against MPD3's 236.7, and the north and south halves separately.

## 6. Known answers and sabotage (run before the data are read)

- **K1 mocks, in this lane's geometry** (sphere d <= 0.8 kpc about the Sun at z_sun, annulus, no latitude cut),
  300,000 stars each, MPD3's three isothermal populations (sigma_z 14, 22, 40 km/s; weights 0.5, 0.35, 0.15) in
  Phi(z) = K (sqrt(z^2 + D^2) - D) + F z^2, F = 2 pi G x 0.01 Msun/pc^3: family A (Phi(0.4) = 300, D = 0.2 kpc),
  B (450, 0.2), C (380, 0.1), five seeds each (11 to 15); no measurement errors.
  **Family Ad (dust):** potential A; each star gets M0 from a luminosity function (60 % Gaussian at 0.45 with width
  0.2, 40 % uniform in [-2, 4.5]) and an extinction integrated through a dust layer of A_G density 1.5 mag/kpc at the
  plane and scale height 0.1 kpc; the query's cut on M0 + A <= 4.0 applies to the truth, and the tracer cuts apply to
  the estimate A_est = A + N(0, 0.15) (M0_est = M0 + A - A_est, in [-1, 1], A_est <= 2.5). Five seeds.
- The line: for each estimator, every family's mean bias over its five seeds within **10 %** of its truth, and on Seg
  family B above family A by more than 100 km^2/s^2. Otherwise NOT SOUND.
- **Sabotages (seed 11 of A, B, C; each must bite, i.e. put at least one family's Seg beyond 10 %):** S1 the s2
  difference term dropped; S2 the volume not applied (nu from counts); S3 velocities times 1.2. Information only, not
  required to bite: S4 the dust family with no dereddening (A_est = 0).
- K2 as in section 1.

## 7. Tags

COMPUTED (scripts + sha256), FITTED (kappa, 5.41, L*), quoted (Widmark+2021; MPD3's numbers). No theorem claimed; no
Lean file. Departures go in DEPARTURES.md; a line changed after a number is seen is POST_HOC and cannot turn a word.
