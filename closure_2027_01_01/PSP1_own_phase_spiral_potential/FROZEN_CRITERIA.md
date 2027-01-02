# PSP1 frozen criteria: our own phase-spiral measurement of the potential 400 pc above the plane at the Sun, from Gaia DR4, against ODF1's flattened cold shape

2027-01-01. Committed alone, before any program of this lane is written, before any mock is drawn, and before any
position or velocity of the Gaia rows is read by this lane. **INFORMATION ONLY.** DR4 is public and the measurer is the
theory's author: not blind under G16-P; moves no gate word; G12's density row is not touched. kappa = 1/2, cold share
5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), never pooled.
Cold dark energy, never a particle. Self-built, simplified after Widmark et al. 2021 (A&A 653, A86) and its Paper I.

**Why.** Our two Jeans measurements (MPD3, MPD6) are held at CANNOT TELL by the disc's north/south difference, which a
one-dimensional equilibrium Jeans analysis cannot remove. The phase spiral carries the potential in its shape and
winding, not in the smooth north/south density, so it should be far less sensitive to that difference. Widmark+2021
measured Phi(400 pc) = 301.8 +- 6.0 km^2/s^2 this way (MPD2: EXCLUDES the flattened shape). This lane measures it
ourselves.

## 0. What was seen before this page (declared)

- MPD1, MPD2, MPD3, MPD5, MPD6 pages and results as committed: ODF1's smallest Phi(0.4) over MPD2's 25 counts is 376.1
  (canonical) and 397.7 (alt); the round reading RM-v 224.8 to 336.6 over the counts (333.7 / 336.6 on McMillan's own);
  halo about 230 to 303.5; baryons alone 209.3 to 308.0; MPD6 Full = 262.0 +- 9.7 (stat) +- 54.2 (total), north 291.4,
  south 223.7. Widmark+2021: 301.8 +- 6.0 and 312.9 +- 11.2.
- MPD6's sample on disk (`_external_data/mpd6_dr4/`, beside the repo, 24 CSV files, 554,390 rows, hashes in
  `closure_2027_01_01/MPD6_low_latitude_dr4_jeans/mpd6_fetch.log`): its printed summary (129,538 giants with
  -1 <= M0 <= 1, 126,992 with single-star RVs; 551,050 of all rows have an RV) was seen. No phase-space map of it has
  been made by anyone in the project. This lane reads it fresh; no new fetch is planned (RVs are not too few).

## 1. Sample (base)

- All 554,390 rows (the query's window: parallax >= 1.2 mas, parallax_over_error >= 10, ruwe < 1.4, bp_rp >= 0.9,
  observed absolute G in [-1.5, 4.0]); MPD6's file check (K2 of MPD6: 24 hashes, no duplicates, total = COUNT) rerun.
- Kinematics and frame: KZD1's `prepare` / `galactocentric` unchanged (R0 = 8.178, z_sun = 20.8 pc, solar motion
  (5.1, 247.3, 7.8); corrected parallax w = parallax - tentative_parallax_bias; single-star RVs only
  (radial_velocity_origin = 'all_source_rvs') with its RV-variability veto), called with its magnitude, latitude and
  distance cuts opened (d <= 0.9 kpc, |b| >= 0).
- **Solar cylinder:** heliocentric in-plane distance d cos b <= **R_c = 0.5 kpc**, Galactic |z| <= **0.6 kpc**. Its
  farthest corner is at 0.80 kpc, inside the query's 0.83 kpc, so the geometry is complete in the cylinder; dust and
  the magnitude window make a selection that depends on position only, which the bulk absorbs (section 2).
- **Phase-space window and bins:** z in [-0.6, 0.6] kpc, 48 bins of 25 pc; w = v_z in [-45, 45] km/s, 45 bins of
  2 km/s. Counts N_ij per bin.
- A count-only step follows this page: the number of stars in the base cylinder (no velocity read) fixes the mock size
  (section 5). Then the mocks run, then the data.

## 2. The estimator (the model)

Poisson likelihood over the bins, with expected counts

    lambda_ij = exp[ bulk(z_i, w_j) + spiral(z_i, w_j) ].

- **Bulk (smooth, potential-free):** a sum of products of Legendre polynomials P_p(z/0.6) P_q(w/45): even-even terms
  p, q in {0, 2, 4, 6} (16), north/south terms p in {1, 3}, q in {0, 2} (4), and w-odd terms q in {1, 3}, p in {0, 2}
  (4): 24 linear coefficients. It carries no potential information and absorbs the smooth north/south asymmetry,
  smooth bulk motions and the position-only selection.
- **Trial potential:** Phi(z) = sum_k 4 pi G rho_k h_k^2 ln cosh(z / h_k), h_k = 0.1, 0.3, 0.9 kpc, rho_k >= 0 (even;
  force monotone in each term). **Phi400 = Phi(0.4) - Phi(0)** in km^2/s^2 is the scored quantity.
- **Spiral:** with z' = z + dz0, w' = w + dw0 (the spiral's centre offsets, free within +-0.05 kpc and +-4 km/s),
  E = w'^2/2 + Phi(z'), z_max(E), vertical frequency Omega(E) = 2 pi / T(E) and angle theta (0 at z' = 0 moving up)
  computed in the trial potential. For m = 1, 2 and five bumps g_k(z_max) = exp(-(z_max - c_k)^2 / (2 x 0.06^2)),
  c_k = 0.1, 0.2, 0.3, 0.4, 0.5 kpc: terms g_k cos(m(theta - Omega t)) and g_k sin(m(theta - Omega t)), 20 linear
  coefficients. t is the time since the spiral was set going (free, 0.1 to 1.5 Gyr).
- For given nonlinear parameters (ln rho_1..3, t, dz0, dw0) the 44 linear coefficients are fitted exactly by Newton
  steps of the Poisson likelihood (a generalised linear model); the nonlinear six are fitted by Nelder-Mead on the
  profile deviance from four starts (t = 0.3, 0.6 Gyr x Phi400 = 280, 420 in a fixed shape); the best deviance wins.
- **Spiral seen:** Delta = deviance(bulk only) - deviance(best) must be >= 25. **Converged:** the best point is not
  on a bound of t or dz0, dw0, and moving all rho_k by +-1 % changes the deviance by less than the Nelder-Mead
  tolerance only at a minimum (printed).
- **Tuning allowed before the gate mocks only:** on development mocks (seeds 101 to 103, never graded) the numerical
  settings (Newton steps, Nelder-Mead tolerance and evaluations, the u-grid of the angle integrals) may be set; the
  model of this section (bulk terms, potential form, bumps, windows, starts) may not. Any change is written in
  DEPARTURES.md as PRE-GATE before the gate mocks run.

## 3. Errors on the data

- **Statistical:** 20 Poisson resamples of the binned counts (seed 1), each refitted from the best point; their
  standard deviation.
- **Systematics**, each the absolute shift from the base (the larger of a pair), in quadrature:
  (a) spiral age: the largest |Phi400 - base| among the multistart minima with deviance within 9 of the best (zero if
  all starts reach the same point); (b) cylinder radius R_c = 0.3 and 0.4 kpc; (c) velocity window |w| <= 35 and
  <= 55 km/s (bins of 2 km/s kept; the bulk's w scale follows the window); (d) z window |z| <= 0.5 kpc (20 pc bins,
  the bulk's z scale follows); (e) z_sun 0 and 27 pc; (f) bulk even degree 4 and 8; (g) bins twice as wide in both
  axes; (h) parallax-bias multiplier 0 and 2; (i) tracer: MPD6's giants only (-1 <= M0 <= 1 dereddened, as MPD6);
  (j) spiral m = 1 only.
- **Estimator floor:** the largest absolute mean bias over the gate mock families (section 5), times the value.
- Printed, not added: inner half (R < R0) and outer half (R > R0) of the cylinder separately; north-only and
  south-only are not possible for a spiral fit (it needs the whole plane) and are not run.
- A variant that is not evaluable (spiral not seen or not converged) is printed and left out (stated).
- sigma_tot = sqrt(stat^2 + sum sys^2 + floor^2).

## 4. Words (per footing; the measurement is footing-free, the model value is not)

n = (ODF1's smallest Phi400 - measured) / sigma_tot, with 376.1 (canonical) and 397.7 (alt).

- **OUR PHASE SPIRAL EXCLUDES THE FLATTENED SHAPE**: n >= 3.
- **ALLOWS**: n < 2. **CANNOT TELL**: 2 <= n < 3.
- **NOT SOUND**: the mock gate (section 5) fails, or a sabotage does not bite (numbers still printed, no word).
- **NOT EVALUABLE**: the base fit's spiral is not seen (Delta < 25), it does not converge, or fewer than 30,000 stars
  are in the base window. Stated with what would make it evaluable.
- Printed beside, information (no word): measured against Widmark+2021 (301.8 +- 6.0, in combined sigma), against
  MPD6's Full (262.0 +- 54.2), against baryons alone (209.3 to 308.0), the round reading (224.8 to 336.6; McMillan's own
  333.7 / 336.6) and the halo (about 230 to 303.5) from MPD5, each in sigma_tot.

## 5. Mock gate (run after the count-only step, before the data are read)

- **Truth potentials** (a different form from the estimator's): Phi(z) = K (sqrt(z^2 + D^2) - D) + F z^2,
  F = 2 pi G x 0.01 Msun/pc^3. **Family W** (Widmark-like): Phi400 = 300, D = 0.2 kpc. **Family O** (ODF1-like):
  Phi400 = 390, D = 0.2 kpc. **Family Wns** (north/south wave): potential W, with the present-day density multiplied by
  1 + 0.15 tanh(z / 0.2 kpc) by rejection (a non-equilibrium asymmetry of the kind that holds MPD6 back).
- **Bulk:** MPD3's three isothermal populations (sigma_z 14, 22, 40 km/s; weights 0.5, 0.35, 0.15) in the truth
  potential. **Spiral:** every star's w is kicked by +4 km/s at time -t_true, then each star is integrated in 1D in the
  truth potential (leapfrog, dt = 0.5 Myr) to today; t_true = 0.5 Gyr (W, Wns) and 0.4 Gyr (O). The midplane is put at
  z = +10 pc and the velocity zero at +1 km/s relative to the frame (the estimator must find the centre).
- **DR4 selection and errors:** positions uniform in the cylinder's disc, the Sun at the frame's height 20.8 pc; each
  star gets dust from MPD6's layer model (1.5 mag/kpc at the plane, scale height 0.1 kpc) and is dropped if A > 2.5;
  z gets a 1.5 % distance error and w a 1 km/s Gaussian error. N = the base data count in the cylinder (count-only
  step), rounded to 10,000.
- Five seeds per family (11 to 15).
- **The gate line:** for each family, the mean Phi400 over its five seeds within **7 %** of the truth; the spiral seen
  (Delta >= 25) in every mock; family O's mean above family W's by more than 50 km^2/s^2. Otherwise **NOT SOUND**.
- **Known answers:** K1 the estimator's potential form, least-squares fitted to each truth Phi on [0, 0.8] kpc,
  reproduces Phi400 within 2 %; K2 in a harmonic potential the angle-frequency code gives Omega = sqrt(4 pi G rho) and
  theta = atan2 form within 1e-3; K3 MPD6's file check passes.
- **Sabotages (seed 11, families W and O; each must bite: a family's Phi400 beyond 7 % of its truth, or the spiral
  not seen):** S1 w -> -w in the mock (the spiral winds the wrong way); S2 velocities times 1.2; S3 heights times 0.8.
- Compute: one or two cores; if a single fit takes more than 3 minutes the numerical settings are tuned on the
  development mocks (section 2), not the model.

## 6. Tags

COMPUTED (scripts + sha256); FITTED (kappa, 5.41, L*); quoted (Widmark+2021; MPD2, MPD5, MPD6 numbers). No theorem
claimed; no Lean file. Departures in DEPARTURES.md; a line changed after a data number is seen is POST_HOC and cannot
turn a word.
