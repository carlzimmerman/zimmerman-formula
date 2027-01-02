# NSJ1 frozen criteria: a wave-aware Jeans estimator that reads the north and south halves of the disc as one even potential plus a disturbance, on MPD6's Gaia DR4 giants, against ODF1's flattened shape, the round reading RM-v and the predicted halo

2027-01-01. Committed alone, before any program of this lane is written, before any mock of this lane is drawn, and
before MPD6's rows are read by this lane. **INFORMATION ONLY.** DR4 is public, the rows were already measured by MPD6
and the measurer is the theory's author: this is not blind data under G16-P and it moves no gate word. G12's density
row is not touched. kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2), every number printed on each, never pooled. Cold dark energy, never a particle. Self-built.

## 0. Seen before this page (declared)

- MPD6 in full (page 6f70399c8e, RESULT, DEPARTURES, `mpd6.out`): Seg = Phi(0.4) - Phi(0.1) = 242.5 +- 8.5 (stat)
  +- 47.4 (total); Full = Phi(0.4) - Phi(0) = 262.0 +- 9.7 +- 54.2; **north half 270.8 / 291.4, south half 205.5 /
  223.7** (Seg / Full); without the north/south term the total would be 29.7 / 38.4 (D3, POST_HOC there). So the
  plain average of the halves (238.2 Seg) is roughly known before this page. What is NOT known: the mean vertical
  velocities per hemisphere and slice, the size of the breathing term defined below, the per-hemisphere fits of this
  lane, the second estimator, and any wave mock.
- MPD5's RM-v and halo Phi400 on the 25 counts (`mpd5_results.json`), MPD3's `mpd3_models.json` (ODF1 and baryons
  alone, seg and phi04 per count). ODF1's smallest: segment 341.6 (canonical) / 361.1 (alt); Phi(0.4) 376.1 / 397.7.
- Literature, qualitative only: the disc near the Sun has a north/south number asymmetry and mean vertical motions of
  order 1 to a few km/s (bending and breathing; Widmark et al.; Bennett & Bovy 2019; Antoja et al. 2018). No number
  from them enters a line.

## 1. The physics: which terms, and why (stated before any data)

Take the vertical moment equation at the Sun's radius, axisymmetric, signed height z, with the mean vertical velocity
vbar(z) and dispersion sigma^2(z) = <v_z^2> - vbar^2 kept apart:

  nu dvbar/dt + nu vbar dvbar/dz + d(nu sigma^2)/dz + (tilt term) = - nu dPhi/dz.

(This is the momentum equation with the 1D continuity equation dnu/dt = - d(nu vbar)/dz used once; the radial flux of
nu vbar is neglected, as the 1D Jeans analysis of MPD3/MPD6 neglects it.) In each hemisphere write u = |z| and
w = v_z * sign(z) (velocity away from the plane), m1_h(u) = <w> in hemisphere h. Then in BOTH hemispheres

  dPhi/du = - (1/nu_h) d(nu_h sigma_h^2)/du - m1_h dm1_h/du - dm1_h/dt - (tilt_h),   h = N, S.

- **Kept and measured:** each hemisphere's own nu_h (that is, ln nu = an even part + an ODD part in z: the odd term
  the brief asks for), its own sigma_h^2, its own mean motion m1_h(u), and the **advection / breathing term
  m1_h dm1_h/du** (integrated: [m1_h^2]/2 across the segment).
- **One even potential:** Phi depends on u only; both hemispheres must give the same dPhi/du.
- **The unknown term is dm1_h/dt**, the acceleration of the mean flow. It cannot be read from one snapshot. Split
  m1 into a bending part m1_bend = (m1_N - m1_S)/2 (the whole disc moving up or down: v_z even in z) and a breathing
  part m1_br = (m1_N + m1_S)/2 (expansion or compression: v_z odd in z). **The average of the two hemispheres'
  equations contains only d m1_br / dt; the bending acceleration cancels exactly** (the equations are linear in the
  time term; no small-amplitude step is needed for this cancellation). The half-difference of the two hemispheres'
  estimates measures the integrated bending acceleration; it is printed as the fitted bending nuisance, not as an error.
- **The breathing acceleration stays.** For a mode of frequency omega, |dm1_br/dt| is of order omega |m1_br|. The page
  fixes a breathing systematic W_b = omega_b * integral_a^b |m1_br(u)| du with **omega_b = 161 km/s/kpc** (twice the
  midplane vertical frequency sqrt(4 pi G rho0) for rho0 = 0.12 Msun/pc^3, the top of MPD1's measured range; the factor
  2 covers the breathing mode's higher frequency and, crudely, the phase at which m1_br passes through zero).
  **W_b is a POSTULATED scale, not a bound**; its coverage is tested on a breathing mock (section 6). m1_br(u) is taken
  from the fits of section 3 (the breathing part vanishes in the plane by symmetry, so the fit is not forced there).

## 2. Data, tracer, frame, slices (MPD6 unchanged, read not refetched)

- MPD6's 24 range files in `_external_data/mpd6_dr4/` beside the repo; each file's sha256 checked against
  `mpd6_fetch.log` (MPD6's K2 line). **K2:** 24 files, no hash mismatch, no duplicate source_id, row total = the logged
  COUNT (554,390). Failing K2 makes the lane NOT EVALUABLE. No refetch unless K2 fails (anonymous ESA TAP only).
- Tracer, frame, RV veto, annulus with KZD1's radial-gradient mapping, volume: MPD6's `tracer` and `fine_volume`
  (imported from `mpd6.py`, unchanged), base config MPD6's BASE (d <= 0.8 kpc, M0 in [-1, 1], A <= 2.5, no latitude cut,
  z_sun 20.8 pc, solar motion (5.1, 247.3, 7.8)). Slices 0.000, 0.025, ..., 0.800 kpc in u, **per hemisphere**; the
  volume per hemisphere is `fine_volume` with hemi = north / south.
- Per hemisphere and slice: N_h (counts, gradient-weighted as KZD1), Nk_h, m1_h = <w>, sigma_h^2 = <w^2> - m1_h^2 -
  <error^2>, <v_R w> (tilt, with MPD6's error subtraction), errors as KZD1 (sqrt(var/Nk)).
- A hemisphere slice is valid when V_h > 0.0005 kpc^3, N_h >= 30, Nk_h >= 30 and sigma_h^2 > 0.
- **Evaluable** only if in EACH hemisphere at least 6 valid slices have u_mid < 0.4 and the lowest valid u_mid is
  <= 0.05 kpc. Otherwise NOT EVALUABLE.

## 3. The estimators

**J1 (primary): hemisphere-joint, one even potential.** In each hemisphere separately: sigma_h^2 an even quartic in u
over valid slices with u_mid <= 0.6 (weights 1/error); ln nu_h a cubic in u over valid slices 0.025 <= u_mid <= 0.475
(weights sqrt(N_h)) for Seg, and a general quartic (1, u, ..., u^4) over u_mid <= 0.475 for Full; m1_h a cubic in u
(1, u, u^2, u^3) over valid slices u_mid <= 0.6 (weights 1/error); tilt k_h from <v_R w> = k_h u as MPD6
(d ln nu/dR = -1/2.6, h_sigma = 3.5 kpc). Hemisphere estimate

  E_h = - [sigma_h^2(b) - sigma_h^2(a)] - int_a^b sigma_h^2 d ln nu_h/du du - [m1_h(b)^2 - m1_h(a)^2]/2 - tilt_h,

  **J1 = (E_N + E_S)/2** (the one even potential; the bending acceleration cancels), bending nuisance
  B = (E_N - E_S)/2 printed. Seg: a = 0.1, b = 0.4. Full: a = 0, b = 0.4.

**J2 (registered second estimator, different wave parametrisation):** one global fit across the plane in signed z
on the valid slices of both hemispheres (slice centres at +-u_mid): ln nu(z) a polynomial of degree 6 in z (all powers
1..6, even and odd) over |z| <= 0.475, with a free constant (so it needs no continuity in nu by hand, but has it);
sigma^2(z) a general quartic in z over |z| <= 0.6; vbar(z) (signed, upward) a cubic in z over |z| <= 0.6; the Jeans
equation in signed z evaluated from these global fits on each side, J2 = the average of the two sides' integrals (the
same one-even-potential condition; the bending acceleration cancels the same way), with the same tilt terms. J2
differs from J1 in the parametrisation (one function across the plane, odd and even parts in one fit, not two
independent halves).

**Headline rule (the word must not hang on one program):** the lane's headline word for each model is J1-Seg's word
if J2-Seg gives the same word; if they differ, the headline is CANNOT TELL (split), both printed. Full gets its own
words from J1-Full and J2-Full, printed beside.

## 4. Errors (J1 and J2 alike, each estimator its own)

- Statistical: bootstrap over stars, 200 resamples (seed 1), standard deviation.
- Systematics, each the absolute shift from the base (the larger of a pair), added in quadrature:
  (a) parallax-bias multiplier 0 and 2; (b) |b| >= 5 deg; (c) M0 window [-1, 0] and [0, 1]; (d) z_sun 0 and 27 pc;
  (e) fit form: sigma^2 even sextic; ln nu one degree lower; m1 linear and quintic (e counts the largest of the four);
  (f) sigma^2 fitted to 0.5 and 0.7 kpc; (g) tilt term off; (h) **the breathing systematic W_b** (section 1, computed
  on the base); (h2) solar vertical velocity 6.8 and 8.8 km/s; (i) annulus half-width 0.3 kpc; (j) extinction scale
  0.8 and 1.2; (k) cap A <= 1.5; (l) d <= 0.6 kpc; (m) 50-pc slices.
- **The north-only and south-only values are printed (information) but are NOT a systematic of J1 or J2**: their
  half-difference is the bending nuisance B, which both estimators remove by construction (section 1). This is the
  single change from MPD6's budget, and it is the reason for this lane.
- Estimator floor: the largest absolute mean bias over all mock families (section 6) of that estimator and quantity,
  times the value, in quadrature.
- A variant that is not evaluable is printed and left out (stated).
sigma_tot = sqrt(stat^2 + sum of systematics^2 + floor^2).

## 5. Models and words

- **ODF1 (per footing):** n = (ODF1's smallest value - measured) / sigma_tot, smallest over MPD2's 25 counts (Seg
  341.6 / 361.1; Full 376.1 / 397.7).
  **OUR WAVE-AWARE JEANS MEASUREMENT EXCLUDES THE FLATTENED SHAPE**: n >= 3. **ALLOWS**: n < 2. **CANNOT TELL**:
  otherwise.
- **Round reading RM-v (per footing) and the predicted halo (footing-free, each M200, then all four together):**
  Full model value = MPD5's Phi400 on each of the 25 counts. Seg model value = the count's baryons-alone segment
  (`mpd3_models.json`) + (15/16) x (the model's Phi400 - the count's baryons-alone Phi400): the round part and the halo
  are taken as of constant density below 0.4 kpc, so their share of Phi(0.4) - Phi(0.1) is 1 - (0.1/0.4)^2 of their
  share of Phi(0.4) (stated approximation; shares x 1.0 and x 0.8 printed as a check; the round share is 16 to 33, so
  the approximation moves the model by at most 2 km^2/s^2). n_count = (model - measured) / sigma_tot.
  **EXCLUDES** the round reading (or halo): |n_count| >= 3 on every count. **ALLOWS**: |n_count| < 2 on at least one
  count. **CANNOT TELL**: otherwise. Counts with n >= 3 (too heavy) and n <= -3 (too light) are listed.
- **NOT EVALUABLE**: K2 or section 2's reach fails. **NOT SOUND**: a mock family, the coverage line, or a required
  sabotage fails (numbers still printed).
- Printed beside, information: baryons alone on every count; Widmark+2021 (301.8 +- 6.0); MPD6's 242.5 and its
  halves; E_N, E_S, B; m1_N, m1_S, m1_br, m1_bend per slice; W_b also with omega_b = 80.5 (one times the frequency).

## 6. Known answers and sabotage (run before the data are read)

**Mock construction (one-dimensional population, MPD6's geometry for the observation).** Potential
Phi(z) = K (sqrt(z^2 + D^2) - D) + F z^2 (MPD6's form, F = 2 pi G x 0.01 Msun/pc^3). Population: MPD6's three
isothermal components (sigma 14, 22, 40 km/s; midplane weights 0.5, 0.35, 0.15), 2,000,000 stars drawn in equilibrium
over |z| <= 3 kpc (inverse CDF on a grid). A wave is injected and the stars are integrated in the fixed potential
(leapfrog, dt = 1 Myr). Observation: positions uniform in the 0.8-kpc sphere about the Sun, mapped with KZD1's
`galactocentric` as MPD6, kept in the annulus and accepted with probability nu_t(z_g) / max, nu_t the evolved
population's histogram in 2-pc bins of signed z; each kept position takes v_z of a random population star of its
bin; v_R ~ N(0, 35); 300,000 kept stars; no measurement errors.

- **Families (five seeds each, 11 to 15):** A0 (Phi(0.4) = 300, D = 0.2), B0 (450, 0.2), C0 (380, 0.1): no wave,
  not evolved. **Aw, Bw, Cw: a bending wave**: every star kicked by v_z -> v_z + V0 at t = 0 (a passing-satellite
  impulse), then evolved for t_w. **Ab: a breathing wave** on potential A: v_z -> 1.10 v_z at t = 0, evolved for t_w.
- **Wave size, calibrated by a frozen rule before data:** on family A, seed 11, try t_w = 0.3, 0.2, 0.1 Gyr in that
  order and for each V0 = 2, 4, ..., 30 km/s in order; take the first pair for which MPD6-style halves differ by
  |E_N - E_S| / truth >= 0.25 on Seg (the data's north/south gap is 65 of about 240, 27 %). If no pair reaches 0.25,
  take the pair with the largest ratio and say so. The pair found is used for Aw, Bw, Cw and (t_w only) Ab.
- **Bias line:** for J1 and J2, Seg and Full, every family's mean bias over its five seeds within **10 %** of its
  truth; on Seg, B0 above A0 by more than 100. Otherwise NOT SOUND.
- **Coverage line (the breathing rule is tested, binding):** in family Ab, for J1-Seg and J2-Seg,
  |mean error| <= max(0.10 x truth, mean W_b over the seeds). Otherwise NOT SOUND.
- Information: MPD6's pooled base estimator and the single halves on every family (how much each is thrown by the
  wave); B and W_b per family.
- **Sabotages (seed 11; each must bite: at least one family beyond 10 % on J1-Seg):** S1 the sigma^2 difference term
  dropped (A0, B0, C0); S2 the volume not applied (A0, B0, C0); S3 velocities times 1.2 (A0, B0, C0); **S5 the north
  half alone in place of the average (Aw, Bw, Cw)**. Information only: S6 the bending term m1 not subtracted
  (m1 set to 0 before sigma^2 is formed, i.e. raw second moment; Aw).
- K2 as in section 2.

## 7. Tags

COMPUTED (scripts + sha256), FITTED (kappa, 5.41, L*), POSTULATED (omega_b, the breathing scale; the constant-density
share of the round part inside 0.4 kpc), quoted (Widmark+2021; MPD5, MPD6 numbers). The cancellation of the bending
term is an algebraic identity of the averaged equations, not a derivation of anything about the theory. No theorem is
claimed; no Lean file. Departures go in DEPARTURES.md; a line changed after a number is seen is POST_HOC and cannot
turn a word. Compute: one or two cores.
