# MPD3 frozen criteria: our own vertical Jeans measurement of the potential 400 pc above the plane at the Sun from Gaia DR4, a second method beside Widmark et al. 2021's phase spiral, against ODF1's flattened cold shape

2027-01-01. Committed alone, before any program of this lane is written and before any star of the DR4 sample is read
below |z| = 0.2 kpc by this lane. **INFORMATION ONLY.** The DR4 rows were fetched for KZD1 (2 Dec 2026) and used there
at |z| >= 0.2 kpc; this lane moves no gate word. G16 is graded only on blind data under G16-P (this is not blind data
under G16-P: the sample was seen and the measurer is the theory's author). G12's density row is not touched.
kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2), never pooled. Cold dark energy, never a particle. Self-built; not independent of the theory's
author.

## 0. What was seen before this page (declared)

- MPD1 and MPD2 in full: ODF1's Phi400 on every count (way S of MPD2: 376.1 to 484.2 canonical, 397.7 to 511.6 alt;
  most generous case the "high" row rescaled to McKee's count over the whole galaxy, 376.1 / 397.7), baryons alone
  (209 to 308), the round reading and the predicted halo (MPD1: 16 to 35 above baryons; halo on McMillan 338.7 to 339.8).
  Widmark+2021: 301.8 +- 6.0 and 312.9 +- 11.2.
- KZD1's DR4 result (kzd1_dr4.out): K_z / 2 pi G at (R = 8.0 kpc, |z| = 0.5 kpc) = 46.56 +- 1.06 (stat) +- 4.03 (total)
  Msun/pc^2, and its other cells at 1.1 and 2.0 kpc. KZD1's fits used slices from 0.2 kpc up. So the rough size of the
  answer could be guessed before this page: a K_z of 47 at 500 pc sits nearer a potential of about 300 than of 400 at
  400 pc. That is why the lane is information only, and why the test below uses the slices below 0.2 kpc that no lane
  has read, and a mock check that must pass before the data are read.
- No DR4 star below |z| = 0.2 kpc has been read by this lane or, as far as the record shows, by KZD1 (its slice edges
  start at 0.2).

## 1. Data, tracers, frame (KZD1's, imported unchanged)

- Rows: KZD1's 825,362 DR4 rows (the 48 chunk files outside git, sha256 as in `kzd1_dr4.out`; read with KZD1's `load`;
  the rows are checked against those hashes before use). Tracers and cuts: KZD1's `prepare` with its BASE_CFG
  (luminous red giants -1 <= M_G <= 1, G <= 15, |b| >= 20 deg, parallax_over_error >= 5, RUWE < 1.4, d <= 6.3 kpc,
  parallax corrected by tentative_parallax_bias, single-star RVs with the variability veto, R0 = 8.178, z_sun = 20.8 pc,
  solar motion (5.1, 247.3, 7.8)). Annulus |R - R0| <= 0.5 kpc (data frame). Stars folded in |z|.
- Slices: edges 0.00, 0.05, ..., 1.50 kpc (30 slices). Volume: KZD1's Monte Carlo effective volume (geometry of the
  cuts only, seed 1, 2e7 points) on these edges. Moments: KZD1's `slice_moments` (v_z^2 minus each star's error term,
  v_R v_z likewise; its radial-gradient mapping to the annulus centre, D1 of KZD1).
- A slice is valid when V > 0.001 kpc^3, at least 30 stars for the density and 30 with velocities, and <v_z^2> > 0.

## 2. The estimator

- Fit (base, F1): over the valid slices with z_mid <= 1.2 kpc, ln nu(z) and ln P(z) (P = nu <v_z^2>) each by
  ln[a1 sech^2(z / (2 h1)) + a2 sech^2(z / (2 h2))] (even and smooth at the plane), weighted least squares with KZD1's
  slice errors (1/sqrt(N) on ln nu; ln P adds the v_z^2 error), best of four starts.
- K_z(z) = -(1/nu) dP/dz - T(z), T = <v_R v_z> (d ln nu / d R - 1/h_sigma), <v_R v_z> = k z fitted over the same slices,
  d ln nu / dR = -1/2.6 kpc^-1, h_sigma = 3.5 kpc (KZD1's defaults).
- **Phi400_J = integral from 0 to 0.4 kpc of K_z dz** (401 points), in km^2/s^2, at the Sun's radius. Also printed:
  K_z / 2 pi G at 0.1, 0.2, 0.4 and 0.5 kpc (the last beside KZD1's 46.56, information).
- **Evaluable** only if at least 6 valid slices have z_mid < 0.4 kpc and the lowest valid z_mid is <= 0.1 kpc. Otherwise
  the word is NOT EVALUABLE.

## 3. Errors

- Statistical: bootstrap over stars, 200 resamples (seed 1), the standard deviation of Phi400_J.
- Systematics, each the absolute shift of Phi400_J from the base (the larger of a pair), added in quadrature:
  (a) parallax-bias multiplier 0 and 2; (b) |b| >= 30 deg; (c) M_G window [-1, 0] and [0, 1]; (d) z_sun 0 and 27 pc;
  (e) fit form F2: KZD1's sum of two exponentials in |z| for ln nu and ln P; (f) upper fit edge 0.9 and 1.5 kpc;
  (g) tilt term off; (h) north only and south only; (i) annulus half-width 0.3 kpc.
- Estimator floor: the larger absolute fractional bias of the two mocks (section 5, K1), times Phi400_J, in quadrature.
- A systematic variant that is not evaluable is printed and left out of the sum (stated).
sigma_tot = sqrt(stat^2 + sum of systematics^2 + floor^2).

## 4. The words (per footing)

The model value is ODF1's most generous case on that footing, MPD2 way S: Phi_min = 376.1 (canonical), 397.7 (alt).
n_J = (Phi_min - Phi400_J) / sigma_tot.
- **OUR JEANS MEASUREMENT EXCLUDES THE FLATTENED SHAPE**: n_J > 3 (then every one of MPD2's 25 cases is excluded too).
- **OUR JEANS MEASUREMENT ALLOWS THE FLATTENED SHAPE**: n_J < 2.
- **CANNOT TELL**: otherwise. **NOT EVALUABLE**: section 2's rule fails. **NOT SOUND**: a mock or a sabotage fails
  (numbers still printed).
Printed beside, information: Phi400_J against Widmark+2021 (301.8 +- 6.0, 312.9 +- 11.2), against baryons alone on
McMillan (308.0), the halo on McMillan (MPD1, 338.7 to 339.8), and against every MPD2 case.

## 5. Known answers and sabotage (run before the data are read)

- **K1 mocks.** Stars placed by rejection in the same cone (Sun at z_sun, |b| >= 20 deg, d <= 6.3 kpc, the annulus),
  200,000 stars in the annulus, three isothermal populations (sigma_z = 14, 22, 40 km/s; midplane weights 0.5, 0.35,
  0.15), nu_i(z) = w_i exp(-Phi(z) / sigma_i^2) in a known potential Phi(z) = K (sqrt(z^2 + D^2) - D) + F z^2,
  D = 0.2 kpc, F = 2 pi G x 0.01 Msun/pc^3; K set so that Phi(0.4) = 300 (mock A) and 450 (mock B) km^2/s^2; v_R
  Gaussian 35 km/s independent of v_z; no measurement errors; seed 2. The estimator (section 2, base) must recover each
  Phi(0.4) within 5 %, and must put mock B above mock A by more than 100 km^2/s^2.
- **K2** the data rows match KZD1's hashes and count (825,362).
- **Sabotages (must bite, on the mocks):** S1 the d<v_z^2>/dz part dropped (K_z = -<v_z^2> d ln nu/dz only); S2 the
  volume correction not applied (nu from counts alone); S3 the velocities scaled by 1.2 before the moments. Each must
  make K1 fail on at least one mock. One that does not bite makes the word NOT SOUND.

## 6. Tags

COMPUTED (scripts + sha256), FITTED (kappa, 5.41, L*), quoted (Widmark+2021 values; KZD1's numbers). No theorem is
claimed; no Lean file. Departures go in DEPARTURES.md; a line changed after a number is seen is POST_HOC and cannot turn
a word.
