# QAC1 FROZEN CRITERIA: the Sun's acceleration from the glide of Gaia DR4 quasar proper motions

Written 2026-12-02 (Gaia DR4 release day) and committed alone, before any quasar proper motion from DR3 or DR4 has been
downloaded or read by this lane. The only file computed so far is `qac1_predictions.py` / `.out` / `.json` (the
registered predictions, step 1, from the record's frozen code; no data). kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 stays ADOPTED. Adopts nothing. Nothing here says the data favour the framework.

## 0. What is measured, and why it needs no stellar distance

A constant acceleration **a** of the solar-system barycentre changes the aberration of every distant source at the rate
**a**/c projected on the sky: proper motion mu(u) = (a - (a.u) u) / c, a dipole "glide" field (the l = 1 spheroidal
vector spherical harmonic). Quasars have no proper motion of their own at this level, so the glide of the quasar field is
the barycentre's acceleration relative to the distant universe. No parallax, distance or rotation curve enters.

The measured **a** is the sum of: (i) the Milky Way's mean (axisymmetric) gravity at the Sun, which is what every
registered model predicts; (ii) non-axisymmetric pulls (bar, spiral arms) and the Sun's position off the mid-plane;
(iii) the direct pull of the LMC on the Sun (about 8e-12 m/s^2, almost perpendicular to the Galactic-centre direction:
its projection on that direction is about 1e-12, 0.5 % of g). Term (ii) is the "peculiar acceleration relative to the
local standard of rest" and is handled by the model floor of section 4.

## 1. The registered predictions (step 1; `qac1_predictions.out`, sha256 of the JSON 5fcf1529...)

- **Form B** = RM-v of CFG553 (the form MWB1 scores as form B), sealed band P2_Vc_R0 over CFG553's five s values, per
  footing: canonical 217.58-234.73 km/s, alt 222.86-240.03 km/s (model frame, R0 = 8.122 kpc). Read through MWB1's own
  `Sealed.band`, hash-gated by MWB1 on CFG553's sha256.
- **LCDM** = LFL1's halo predicted in advance (NFW with the frozen SBP1 concentration relation and contraction, four
  masses 0.85 / 1.01 / 1.17 / 1.38e12, no parameter fitted to the Milky Way), band over the five s values and the four
  masses: 228.71-251.25 km/s, footing independent. This is the like-for-like rival; the NFW fitted to DR3 is not scored.
- **Prediction for the radial (toward the Galactic centre) acceleration:** g_R = V_c(R0)^2 / R0 (the radial gradient of
  the axisymmetric potential; a non-circular solar velocity does not enter an acceleration). At R0 = 8.122 kpc:
  form B canonical 1.889-2.199e-10 m/s^2, form B alt 1.982-2.299e-10, LCDM 2.087-2.519e-10. The bands at R0 = 8.178,
  8.275 and 8.34 kpc are in the .out file.
- **R0 and solar position (external, fixed):** the record's R0 robustness set {8.122, 8.178, 8.275, 8.34} kpc (GRAVITY
  2018, 2019, 2021 and the GRAVITY 2021 alternative; as MWB1 / LFL1). The glide needs no solar velocity. The vertical
  prediction uses z_sun = 20.8 pc (Bennett and Bovy 2019) and each form's sealed nu_z^2(R0) (CFG553 P1_nuz2_R0):
  a_z = -nu_z^2 z_sun, about -3.8e-12 m/s^2. It is information only (section 6).
- No registered model predicts the azimuthal component; it is printed as information.

## 2. Source selection

- **DR4:** `gaiadr4.gaia_crf4` with `in_crf4` true, joined on `source_id` to `gaiadr4.gaia_source`; keep
  `astrometric_params` in {31, 95} (5- and 6-parameter solutions, no acceleration / orbital bits); drop
  `unreliable_astrometry` true (null kept); require finite pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr. No
  magnitude cut. Columns fetched: source_id, ra, dec, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,
  phot_g_mean_mag, astrometric_params, unreliable_astrometry.
- **DR3 (rehearsal and twin):** `gaiadr3.agn_cross_id` joined to `gaiadr3.gaia_source`, `astrometric_params_solved` in
  {31, 95}, same finiteness rule, no magnitude cut (Klioner et al. 2021 used the Gaia-CRF3 sources; this is the closest
  public selection).
- If a named DR4 column does not exist or is typed differently, a dated DEPARTURES.md entry names the substitute
  before the DR4 fit is run; no other change. The query runs as one ESA async TAP job per release, one at a time, never
  in parallel with another of this lane's jobs; on HTTP 429 the lane waits 10 minutes or more. The release-day chain has
  priority.
- Known issues checked (DR4LIT1 SCAN): quasar parallaxes are biased (not used here); the proper-motion small-scale RMS
  is 3.5 microarcsec/yr per component (DR3 9.9); proper motions of quasars are not named among the known issues. The
  frame rotator removed only the spin, not the glide (DR4 documentation 4.4.7: the acceleration parameters were not used
  by the frame rotator), so the glide survives in the published proper motions, as in EDR3.

## 3. The fit

- Model: mu(u) = sum over the l = 1 glide (3 components, Cartesian ICRS, mu = projection of a/c on the sky), the
  l = 1 spin (3 components, mu = omega x u) and the spheroidal and toroidal vector spherical harmonics of degree
  l = 2 ... l_max (real basis: grad Y_lm and u x grad Y_lm on the sphere). Degrees are fitted together, never singly.
- **Baseline l_max = 3.** Variants l_max = 1, 2, 4, 5, 6, 7, 8 are fitted for the systematic term only.
- Weights: the inverse of each source's 2x2 proper-motion covariance (pmra_error, pmdec_error, pmra_pmdec_corr).
- Outlier clipping: X_i = sqrt(r_i^T C_i^-1 r_i) of the residual; reject X_i > 4.1 x median(X); refit; iterate until
  the rejected set does not change (at most 20 iterations). The clipping is done separately for each l_max.
- Formal covariance of the parameters: the inverse normal matrix, multiplied by chi^2 / (2N - p) of the kept sources if
  that ratio exceeds 1.

## 4. Conversion and error budget

- **a** = c x glide (glide in rad/s); the amplitude A = |glide| in microarcsec/yr. **a** is rotated from ICRS to
  Galactic with astropy's ICRS -> Galactic matrix. Components: g_R = **a** . x_hat (x_hat toward l = 0, b = 0; positive
  toward the Galactic centre), g_phi = **a** . y_hat (toward l = 90), a_z = **a** . z_hat (toward the north Galactic pole).
  The 0.05 degree offset of Sgr A* from (0, 0) changes g_R by less than 1e-6 relative and is ignored.
- sigma_stat: the formal error of g_R at l_max = 3 (section 3).
- sigma_lmax: max over l_max in {4, 5, 6, 7, 8} of |g_R(l_max) - g_R(3)| (conservative; it includes some noise).
- sigma_mag: from the baseline fit on G < 19 and G >= 19 separately, D = g_R(bright) - g_R(faint) with error s_D;
  sigma_mag = sqrt(max(0, D^2 - s_D^2)) / 2.
- sigma_floor (model side, the Sun's peculiar acceleration from non-axisymmetric pulls and the LMC): 4 % of the
  measured g_R, i.e. MWB1's 2 % V_c model floor carried to g ~ V^2.
- sigma_total = quadrature sum of the four. Each is printed.

## 5. The comparison rule and label words (radial component g_R)

With d(m, B) = 0 inside band B, else the distance to its nearest edge in units of sigma_total (CFG553 / MWB1 scalar
rule), computed at each R0 of the set:

- **Per form, per footing:** CONSISTENT if d <= 2; EXCLUDED if d >= 3; IN TENSION otherwise. For form B canonical, form
  B alt and LCDM's predicted halo separately.
- **Like for like (LFL1's words), per footing:** FORM B PREFERRED if d_F <= 2 and d_L >= 3; PREDICTED HALO PREFERRED if
  d_L <= 2 and d_F >= 3; BOTH EXCLUDED if both >= 3; LEVEL otherwise.
- **R0 robustness:** a label must be the same at all four R0, else it reads "<label set> (R0 dependent)" and the
  like-for-like word reads LEVEL (R0 dependent).
- Never "confirmed", never "LambdaCDM excluded": L is one construction with four masses to choose from, form B none.
  A preference for L is printed with the same weight and not softened. The footings are never pooled.

## 6. Information only (no label)

The amplitude A and direction (alpha, delta; l, b), g_phi, a_z against each form's -nu_z^2 z_sun, the spin vector, and
the l_max and magnitude-split tables.

## 7. Checks before the DR4 fit (each printed PASS / FAIL)

- **R1 rehearsal (code path, not a result):** the baseline fit on the DR3 selection must reproduce Klioner et al. 2021
  (A&A 649, A9; Gaia EDR3 = DR3 astrometry): amplitude 5.05 +- 0.35 microarcsec/yr, direction alpha = 269.1 +- 5.4 deg,
  delta = -31.6 +- 4.1 deg. PASS if |A - 5.05| <= 0.35 and the direction lies within 2 x their errors in each
  coordinate. On FAIL the DR4 fit is still run and printed, but no DR4 label is printed until a dated DEPARTURES.md entry
  explains the failure.
- **T1 twin (injection):** a known glide (amplitude 10 microarcsec/yr toward alpha = 45 deg, delta = +30 deg) is added
  to every DR3 proper motion; the recovered glide minus the uninjected glide must equal the injection to 0.05
  microarcsec/yr in each component, and g_R must move by the injected g_R to 1 %. CAUGHT = PASS.
- **T2 twin (no leakage):** a pure spin of 10 microarcsec/yr about the same axis is added instead; the glide must move by
  less than 0.05 microarcsec/yr in each component.
- **T3 mutate:** the sign of the ICRS -> Galactic g_R projection is flipped in a copy of the conversion; R1's
  direction test and the sign of g_R must catch it (g_R from DR3 must be positive in the unmutated code).
- A synthetic self-test (a pure glide plus noise on random positions) recovers the input to its formal error.

## 8. Outputs and deposit

`qac1_fit.py` (fit, checks, scoring), `qac1_dr3_rehearsal.out`, `qac1_twins.out`, `qac1_dr4.out` / `.json`,
`RESULT.md`. Data files are kept outside git (paths in the README, no home paths). If any part goes toward a deposit, a
Lean certificate of the headline inequalities (each d against 2 and 3) is added; no Zenodo deposit without the owner's
go.
