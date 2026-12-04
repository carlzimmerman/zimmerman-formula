# QAC2 FROZEN CRITERIA: where does the excess of the Gaia DR4 quasar glide live?

**POST HOC. INFORMATION ONLY.** Written 2026-12-04 and committed alone, before any code that fits a subsample and before
any new number. The lane is not blind: everything listed in section 1 is already known. It uses only files on disk; no
network. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. QAC1's frozen
labels (form B EXCLUDED on both footings, LCDM's predicted halo CONSISTENT, like for like PREDICTED HALO PREFERRED, A1
LEVEL) stand and are not changed by anything this lane prints. The glide itself does not depend on the footing; the
footings enter only through QAC1's model bands, which this lane does not re-score.

## 0. Question

A true acceleration of the Solar System barycentre puts the same glide (l = 1 spheroidal dipole) into every subsample
of quasars. QAC1's radial component g_R sits about 0.45-0.6e-10 m/s^2 above every direct V_c^2/R0 (2.08-2.21e-10).
(a) Is that level the same over the sky and over source classes, or does a part of the sample carry it? (b) Did the
glide of the same sources move between DR3 and DR4 by more than noise allows? Neither answer says whether the excess
is physical; a frame-wide systematic would also read uniform (section 9).

## 1. What is already known (disclosed; the lane is not blind)

- QAC1 (`closure_2026_12_02/QAC1_quasar_solar_acceleration/`): DR4 baseline g_R = 2.668e-10 (stat 0.049; total 0.120
  with the 4 % floor), A = 5.82 +- 0.11 microarcsec/yr, 2,150,487 sources, 2,150,225 kept. l_max ladder (full sample)
  g_R = 2.770, 2.673, 2.668, 2.692, 2.692, 2.660, 2.663, 2.683 for l_max 1..8. G < 19 / >= 19: 2.684 / 2.654.
- QAC1 red team: |b| > 30 deg 2.558 +- 0.087; sources new in DR4 2.590 +- 0.149; G < 20 2.704 +- 0.053; sources in the
  DR3 selection with DR4 motions 2.701 +- 0.053; unreliable_astrometry kept (all 2,827,692) 2.667 +- 0.049. DR3
  rehearsal g_R = 2.42 (total 0.24). a_z = -0.14 +- 0.06e-10, g_phi = -0.18 +- 0.05e-10 (models predict about -0.04 and
  0). Direct V_c^2/R0 = 2.08-2.21e-10 (gap 2.7-3.9 sigma with the floor).
- Outside, PROVISIONAL (abstract through a web summariser, DR4LIT4): the Gaia Collaboration's DR4 paper gives
  5.83 +- 0.14 microarcsec/yr and (2.69 +- 0.06)e-10 m/s^2. The amplitude is reproduced; this lane does not test the fit.
- Model bands from QAC1 (quoted, not re-scored), g_R at R0 = 8.122 kpc in e-10 m/s^2: form B canonical 1.889-2.199,
  form B alt 1.982-2.299, LCDM predicted halo 2.087-2.519 (footing independent).

## 2. Data and columns (listed before any fit)

- `data/dr4_crf_pm.fits` (QAC1's folder, read-only, 2,827,692 rows): source_id, ra, dec, pmra, pmdec, pmra_error,
  pmdec_error, pmra_pmdec_corr, phot_g_mean_mag, astrometric_params, unreliable_astrometry.
- `data/dr3_crf_pm.fits` (1,614,173 rows): the same without unreliable_astrometry, with astrometric_params_solved.
- **No colour, no redshift column exists in either file.** Those splits are not done (they would need a fetch). The only
  astrometric-quality columns are the proper-motion errors, astrometric_params (99.9 % are 95, so no split) and the
  unreliable_astrometry flag.
- Baseline sample = QAC1's frozen DR4 selection (finite, unreliable_astrometry not true): 2,150,487 sources, loaded with
  QAC1's own `load` rule. Galactic (l, b) from astropy's ICRS -> Galactic; ecliptic latitude beta from astropy's
  BarycentricMeanEcliptic.

## 3. The fit and the estimator

- **Data values:** every subsample is fitted with QAC1's frozen code (`qac1_fit.Data(..., lmax=3)` and `qac1_fit.fit`
  with its mask argument: glide + spin + spheroidal and toroidal l = 2..3, covariance weights, 4.1 x median clipping
  computed inside the subsample, chi^2/dof inflation) and converted with `qac1_fit.convert`. QAC1's files are imported
  read-only (`python3 -I -B`, no bytecode written).
- **l_max > 3 (ladder, section 7):** a chunked replica of the same algorithm on the same whitened basis (QAC1's
  `basis_columns` and whitening, built in chunks so memory stays under 6 GB). It must reproduce QAC1's full-sample
  g_R at l_max 4, 5, 6 (2.692, 2.692, 2.660) to 0.002e-10 and Q.fit at l_max 3 to 0.001e-10 (check R2).
- **Reproduction check R1:** the full baseline sample through Q.fit at l_max 3 must give g_R = 2.668 +- 0.001e-10 and
  kept 2,150,225 (+- 2). If R1 or R2 fails, the lane's word is NO WORD.

## 4. Splits (K = 17 comparisons)

Each comparison is a part P against its complement in the same population (P and its complement are disjoint, so their
noise is independent). Statistic: D = g_R(P) - g_R(complement).

| id | family | parts (comparisons) |
|---|---|---|
| H | headline, Galactic latitude | \|b\| < 30 vs \|b\| >= 30 (1). Chosen because QAC1's red team found this cut lowers g_R (disclosed). |
| G1 | Galactic latitude bands | \|b\| < 20, 20-40, >= 40 deg; each band vs the other two (3) |
| G2 | Galactic hemispheres | b > 0 vs b < 0 (1) |
| E1 | ecliptic latitude bands | \|beta\| < 25, 25-50, >= 50 deg; each vs the other two (3) |
| E2 | ecliptic hemispheres | beta > 0 vs beta < 0 (1) |
| M | magnitude thirds | G tertiles of the baseline sample; each vs the other two (3) |
| Q | astrometric quality at fixed magnitude | q = sqrt(pmra_error x pmdec_error) / median of the same in 0.1-mag G bins; thirds of q; each vs the other two (3) |
| R | release membership | source_id in the DR3 file (finite) vs new in DR4 (1) |
| U | reliability flag | the 677,205 DR4 CRF sources with unreliable_astrometry true (QAC1 dropped them), fitted alone, vs the whole baseline (1) |

**Look-elsewhere allowance:** Bonferroni over K = 17 two-sided comparisons at a family-wise 0.05:
**z_K = 2.974.** Every z is also printed after the allowance, z_after = Phi^-1(1 - min(1, K p_local) / 2).

## 5. Error calibration on mock skies (the masked-sky coupling)

A glide fitted on part of the sky couples to l = 2, 3 and to higher degrees the part cannot separate, so formal errors
and zero-mean differences are not assumed.

- **Truth sky:** the full baseline sample fitted at l_max = 6 (replica, clipping as frozen). It carries the real l = 2..6
  structure, so a part's l_max-3 fit inherits the coupling it would have under a uniform glide.
- **Mock universe:** sources whose whitened residual about the truth satisfies X <= 4.1 x median(X) (the frozen clipping
  rule applied about the truth, so no subsample fit is needed); the flagged sample U gets its own median.
- **Mock skies:** y_mock = truth + s_i (y_i - truth_i) in whitened units, with s_i = +-1 per source at random
  (Rademacher). Each source keeps its own residual size and tail; spatially coherent residual structure is destroyed,
  which is the null. **500 mocks**, seed 20261204.
- **Mock estimator:** on a fixed source set the frozen estimator without clipping is linear, g_R = w . y with
  w = A (A^T A)^-1 c. Each part's and complement's w is built from the mock universe. (On data, clipping removes about
  1e-4 of sources; the mocks ignore it.)
- **Calibrated z:** z = (D_obs - mean_mock(D)) / sd_mock(D). mean_mock(D) is the coupling offset expected under a
  uniform glide plus the measured l <= 6 field. The uncorrected D / sd_mock and the formal error ratio sd_mock / sigma_formal
  are printed for every part and every difference (this is the calibration shown).

## 6. Power (stated in `qac2_forecast.out` before the data run; uses mocks only, no subsample of data is fitted)

For each comparison, power = Phi(0.5e-10 / sd_mock(D) - z_K) + Phi(-0.5e-10 / sd_mock(D) - z_K), the chance of reaching
|z| >= z_K for a true difference of 0.5e-10 m/s^2. **A comparison with power < 0.80 carries no word** (its numbers are
printed as information). The forecast file is committed before the run.

## 7. l_max ladder

g_R at l_max 1..6 for the full sample, for both sides of H, and for the paired difference (section 8). The radial
component **moves with l_max** if, for the full sample or for either side of H, max over l_max in {4, 5, 6} of
|g_R(l_max) - g_R(3)| exceeds 3 x the mock sd of that difference (mocks as section 5, with the l_max-l estimator).
D_H is printed at each l_max 2..6. l_max 1 and 2 are information (the l = 2 coupling is known from QAC1).

## 8. Paired release test (same sources, DR4 motion minus DR3 motion)

- Common sources: baseline DR4 sample (after the full-sample clipping) whose source_id is in the DR3 file with finite
  astrometry. Delta mu = mu_DR4 - mu_DR3 at the DR4 position, fitted with Q.fit at l_max 3 (clipping as frozen),
  weighted by the DR3 covariance (any fixed weight is unbiased; DR3's dominates Delta).
- **Expected variance.** DR4 (66 months) contains DR3's 34 months. If each release were the optimal estimate from its
  data, Cov(mu_3, mu_4) = Var(mu_4) (nested estimators), so Var(Delta) = C_3 - C_4, about 0.86 C_3 for a T^-1.5 scaling.
  The analytic sigma of g_R(Delta) is printed under that nested form (C_3 - C_4, each source's matrix floored at zero
  eigenvalue) and under independence (C_3 + C_4), with chi^2 / dof of Delta under each. Because the releases differ in
  calibration and processing, the analytic form is uncertain: **the mock sd governs.** Mocks: truth = the fitted Delta
  model with its glide set to zero; y_mock = truth + s_i x residual_i (Rademacher), 500 mocks.
- Statistic: z_P = g_R(Delta) / sd_mock, and chi^2_3 of the three glide components of Delta with the mock covariance.
- Also printed: g_R of the common sources from DR3 alone and from DR4 alone (frozen fit each).
- Power: Phi(0.5e-10 / sd - 3) + Phi(-0.5e-10 / sd - 3); NOT DECIDABLE if < 0.80.

## 9. Contamination forward model (information; feeds reading (ii), no word of its own)

Stellar contaminants carry the reflex of the Sun's motion relative to their population, mu = -(v - (v.u) u) / (4.74 d)
(mas/yr for km/s and kpc): a glide pattern whose vector is -v/d. Sun's velocity relative to each population
(x toward the Galactic centre, y toward rotation, z to the north pole), km/s, with the solar peculiar motion
(11.1, 12.24, 7.25) and V_LSR = 235:
- halo (non-rotating): (11.1, 247.24, 7.25); line-of-sight number density proportional to d^2 d^-3.5, d in 5-100 kpc;
- thick disk (lag 50): (11.1, 62.24, 7.25); d^2 exp(-d |sin b| / 0.9 kpc), d in 0.5-20 kpc;
- thin disk: (11.1, 12.24, 7.25); d^2 exp(-d |sin b| / 0.3 kpc), d in 0.1-10 kpc;
- sky placement: (a) contaminants are a random 1 % of baseline positions; (b) a random 1 % drawn only from |b| < 30.

Each contaminant's motion = reflex + its own quasar-like noise draw; X about the truth decides whether the frozen clipping
removes it. The surviving contaminants' (Delta g_R, Delta g_phi, Delta a_z) at 1 % come from the full-sample estimator.
f_needed = 1 % x 0.5e-10 / Delta g_R (only if Delta g_R > 0). A population **CAN** add +0.5e-10 only if all three hold:
f_needed <= 100 %; the predicted clipped count f_needed / 1 % x n_clip(1 %) <= 262 (QAC1's observed clipped count, all of
which would then have to be contaminants); and the cleaned g_phi_obs - Delta g_phi and a_z_obs - Delta a_z lie within
3 sigma of the model values 0 and -0.04e-10. Else **CANNOT**. A pattern needing Delta g_R > 0 from a v_x > 0 population
(stars appear to move away from the Galactic centre) cannot raise g_R; that is printed as such.

## 10. Twins (pass lines fixed here; run on mock skies before the data run, printed in `qac2_forecast.out`)

- **TW1 uniform:** 10 mocks with an extra uniform glide of +0.5e-10 along Galactic x on every source. Must read uniform
  (no comparison at |z| >= z_K) in >= 9 of 10.
- **TW2 low latitude:** 10 mocks with a glide along Galactic x on |b| < 20 sources only, amplitude set so that the
  full-sample estimator rises by 0.5e-10. The G1 band |b| < 20 must reach z >= +z_K in >= 8 of 10.
- **TW3a sign flip (code):** the conversion is mutated (Galactic x row negated, QAC1's own `QAC1_MUTATE=3` switch); R1
  must FAIL (it is CAUGHT if g_R comes out negative or off 2.668).
- **TW3b sign flip (sky):** 10 mocks with the truth's g_R reversed on b < 0 sources (inject -2 x the truth glide's x part
  there). G2 must reach |z| >= z_K in >= 9 of 10.
- **TWP paired:** 10 Delta mocks with +0.5e-10 injected must reach |z_P| >= 3 in >= 8 of 10; 10 null Delta mocks must
  stay below 3 in >= 9 of 10.
- **If any twin fails, the lane's word is NO WORD** and every table is still reported.

## 11. Second path for the headline split H

Independent code and estimator: proper motions binned into 3,840 equal-area Galactic cells (40 bins in sin b, so
|b| = 30 deg is a cell edge, x 96 in l); in each cell the inverse-variance (diagonal errors only) weighted mean motion and
mean position; the cells fitted by weighted least squares with a basis written separately: l = 1 glide and spin, and
l = 2, 3 from the gradients of the real harmonic polynomials (x y, y z, x z, x^2 - y^2, 2 z^2 - x^2 - y^2 and the seven
cubics), projected on the sky, plus u x gradient. No clipping (cells average outliers). Applied to both sides of H and,
linearly, to the same 500 mocks. **AGREE** if |D_2 - D_1| <= 3 x sd_mock(D_2 - D_1) and both paths make the same
threshold decision (|z| >= z_K or not, each with its own mock calibration). If not AGREE, H carries no word.

## 12. Words (pre-declared)

Order of precedence:
1. **NO WORD** if R1 or R2 fails or any twin fails.
2. Split word, from the powered comparisons only (H only if the second path AGREES):
   - **THE EXCESS LIVES IN A PART OF THE SAMPLE (named)** if any powered comparison has |z| >= z_K = 2.974; the part with
     the higher g_R is named, with its comparison and z after the allowance.
   - **THE EXCESS IS UNIFORM** if no powered comparison reaches z_K and powered comparisons exist in each of three groups:
     Galactic latitude (H or G1 or G2), ecliptic / scanning (E1 or E2), and magnitude (M).
   - **NOT DECIDABLE (no power)** otherwise.
3. Release word: **THE TWO RELEASES DISAGREE ON THE SAME SOURCES** if |z_P| >= 3 or chi^2_3 >= 14.16 (p = 0.0027);
   **THE TWO RELEASES AGREE ON THE SAME SOURCES** if neither and the paired power >= 0.80; else NOT DECIDABLE.
The lane's word is the split word and the release word together (or NO WORD).

## 13. Order and files

This file alone; then `qac2_common.py` (loading, estimator weights, mocks), `qac2_forecast.py` / `.out` / `.json`
(power and twins; no subsample of data fitted), committed; then `qac2_run.py` / `.out` / `.json`, one run; then
`RESULT.md` (word first; tables; two readings at equal strength; caveats). Departures only in an append-only
`DEPARTURES.md`, each written when it happens and before the number it affects. Large arrays under
`_external_data/qac2_work/` (not in git). Never "confirm", "support", "rule out" or "close".
