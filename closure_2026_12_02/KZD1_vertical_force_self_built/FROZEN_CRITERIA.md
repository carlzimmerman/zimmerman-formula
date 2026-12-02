# KZD1 FROZEN CRITERIA: a self-built vertical Jeans measurement of K_z(R, |z|) from Gaia DR4 six-dimensional data

Written 2026-12-02 (Gaia DR4 release day) and committed alone, before any code of this lane exists, before any model
number of this lane is computed and before any DR3 or DR4 row of this lane is queried. One of five new DR4 lanes the
owner asked for (relayed by the lead session). kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays
ADOPTED; not theory closed. **Self-built only; not independent of the theory's author.** Nothing here says the data
favour the framework. Adopts nothing.

## 0. Standing of this lane against the record (read first)

- Decision 2026-11-25 (line 16) gives the vertical rows P1, P3, P4 **no self-built analysis** and says none may be
  added after 2026-12-02; decision 2026-12-02g says nothing chosen after the release gets a registered label. This
  lane is written on release day at the owner's request, but its method is chosen after the release opened. So:
  **no label printed here is a registered label of MW11, MW12 or MW13.** Those rows keep waiting for a qualifying
  published DR4 analysis (decision 2026-11-24b section 4), and this lane never overrules or joins them. Every label
  below is a KZD1 lane label and is printed with the words "KZD1 lane label, self-built, not a registered label".
- The registered brackets (CFG553, sealed f8bea44f...; decision 2026-11-24b section 2) are the census bands of three
  readings of the law's cold component: RM-v, RM-phi (round) and PD (phantom disc). Form B does not fix the vertical
  shape (open item 1, decision 2026-11-09); its vertical rows are kill-only on the union of the three bands. RM-phi and
  PD are not form B's in-plane reading; read alone they are history (decision 2026-12-02g item 3).

## 1. Data and sample

**Query (DR4; one async TAP query per source_id chunk, one at a time, after no `build_catalog.py --release dr4`
process runs; on HTTP 429 back off 10 minutes or more):** `gaiadr4.gaia_source` LEFT JOIN `gaiadr4.all_source_rvs`
on source_id, columns source_id, l, b, parallax, parallax_error, tentative_parallax_bias, pmra, pmdec, pmra_error,
pmdec_error, pmra_pmdec_corr, parallax_pmra_corr, parallax_pmdec_corr, phot_g_mean_mag, bp_rp, ebpminrp, ruwe,
radial_velocity, radial_velocity_error, radial_velocity_origin, rv_renormalised_gof, rv_chisq_pvalue,
rv_nb_stat_transits_robust, with the server-side cuts
- phot_g_mean_mag <= 15.0, ABS(b) >= 20, parallax_over_error >= 5, ruwe < 1.4, bp_rp >= 0.9;
- observed absolute magnitude M_obs = G + 5 log10(parallax / mas) - 10 in [-1.5, 1.5] (a margin around the tracer
  window, which is applied after the bias correction);
- parallax >= 0.12 mas (a margin around d_max).
No RV condition on the server: the density sample needs every star, the kinematic sample is a subset.
Chunks: twelve source_id ranges of equal width (the G3 layout). Each chunk's ADQL text and sha256 of its file are
recorded. Stars with null parallax (the NSS known issue) do not pass the cuts and are not recovered.

**Parallax bias.** DR4 primary: corrected parallax = parallax - tentative_parallax_bias (ESA's sign; rows with null
bias keep the uncorrected parallax and are counted). Distance d = 1 / corrected parallax.
DR3 rehearsal: corrected parallax = parallax + 0.017 mas (Lindegren+21 global QSO offset), no per-star recipe.

**Tracer (primary): luminous red giants**, M_obs (with the corrected parallax) in [-1.0, 1.0], bp_rp >= 0.9,
ruwe < 1.4, parallax_over_error >= 5, |b| >= 20 deg, d <= d_max = 6.3 kpc. A star with M_obs <= 1.0 at d <= 6.3 kpc
has G <= 15.0, so the density sample is complete in this window by construction (observed-frame magnitudes include
extinction; the extinction-dependent mix of the window is a systematic, section 4).
- **Density sample:** every tracer star.
- **Kinematic sample:** tracer stars with a non-null radial_velocity (gaia_source publishes only valid RVs),
  radial_velocity_origin = 'all_source_rvs' (single-star solutions; NSS, LIA and variability-model RVs excluded),
  and not RV-variable by ESA's suggested selection (excluded if rv_chisq_pvalue < 0.01 AND rv_renormalised_gof > 4 AND
  rv_nb_stat_transits_robust >= 10). has_epoch_rv is not used (known issue). |v| relative to the local circular
  frame < 600 km/s (halo-star cut).
- **Second tracer (robustness):** the same cuts split at M_obs = 0.0: bright [-1.0, 0.0) and faint [0.0, 1.0].

**Frame:** SB1's (sb1_curve_a2.py): R0 = 8.178 kpc, z_sun = 0.0208 kpc, v_sun = (5.1, 247.3, 7.8) km/s, astropy
Galactocentric. Folding: |z|; v_z -> v_z sign(z) and v_R v_z -> v_R v_z sign(z).
**Model frame:** CFG553's R0 = 8.122. A grid cell at model radius R_cell is measured in the annulus centred on
R_meas = R_cell x 8.178 / 8.122 (CFG553 section 4 R0 rule); z is not rescaled.

## 2. Binning

- Cells: CFG553's P1 grid, R_cell = 5, 6, ..., 16 kpc and |z|_c = 0.5, 1.1, 2.0 kpc (36 cells), plus R0 itself
  (R_cell = 8.122, i.e. R_meas = 8.178) at |z|_c = 1.1 and 2.0 for MW11 and MW13.
- Annulus half-width 0.5 kpc in R_meas. Vertical slices 0.1 kpc wide from |z| = 0.2 to 3.0 kpc.
- The **effective volume** of each annulus x slice is the volume of {annulus, slice, |b| >= 20 deg, d <= 6.3 kpc}
  computed by Monte Carlo (uniform points, seed 1, at least 2e7 points in the 6.3 kpc sphere around the Sun).
- A cell is **MEASURED** if its local window (section 3) has at least 5 slices each with effective volume > 0.002 kpc^3,
  >= 30 density stars and >= 30 kinematic stars. Otherwise it is printed NOT MEASURED and never filled.

## 3. The Jeans estimator

Axisymmetric, steady-state vertical Jeans equation with non-centred second moments, folded in |z|:

  K_z(R, z) = - <v_z^2> d ln nu / dz - d<v_z^2>/dz - T(R, z),   T = (1 / (R nu)) d(R nu <v_R v_z>)/dR,

with K_z = dPhi/d|z| > 0 and reported as K_z / (2 pi G) in Msun/pc^2 (2 pi G = 27.0234 (km/s)^2 kpc^-1 per Msun pc^-2).
- nu(z): density-sample counts per slice / effective volume. **Local fit:** for each cell, ln nu fitted by a quadratic
  in z over the slices with |z - z_c| <= 0.5 kpc (and |z| >= 0.2), weighted by Poisson counts; d ln nu/dz at z_c.
- <v_z^2>(z): per slice, the mean of v_z^2 minus the mean of the propagated per-star variance of v_z (linear
  propagation of parallax, pmra, pmdec (with their correlation) and RV errors by finite differences through the same
  frame transform); fitted by a quadratic in z over the same window, weighted by its bootstrap-free analytic error
  (variance of v_z^2 / N); value and slope at z_c.
- **Tilt term, primary:** <v_R v_z> measured per slice (error-corrected likewise), fitted as k z (a line through the
  origin) over the window, value at z_c; the radial derivative by spherical alignment with a declared scale:
  T = <v_R v_z>(z_c) x (d ln nu / dR - 1 / h_sigma), with h_sigma = 3.5 kpc and d ln nu / dR measured at z_c from the
  window-fitted ln nu of the annuli within +-1.5 kpc of the cell (a linear fit in R; if fewer than 3 annuli are
  MEASURED, d ln nu/dR = -1/2.6 kpc^-1 is used and flagged).
- Rotation (mean v_phi) terms do not enter the vertical equation; no other term is added.

**Column and density quantities at R0 (MW13), from the same K_z:**
- Sigma_true(|z| < 1.1) = K_z(R0, 1.1)/(2 pi G) + (1 / 2 pi G) x 1.1 kpc x 2 beta V_c^2 / R0^2, with V_c and beta =
  d ln V/d ln R from the record's committed DR4 self-built curve (`release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json`,
  bins with 6 <= R <= 11 kpc, weighted least squares in ln V vs ln R; V_c at R0 by the same fit). Errors propagated.
- Sigma_dark(|z| < 1.1) = Sigma_true - Sigma_baryon(census, s), compared per s value (the baryon column is the model's).
- rho_dark,slab = [Sigma_true(<2.0) - Sigma_true(<1.1) - (Sigma_b(<2.0) - Sigma_b(<1.1))] / (2 x 0.9 kpc), the mean
  dark density over 1.1 < |z| < 2.0 at R0, in Msun/pc^3 and GeV/cm^3. Each model's prediction of **this same slab
  quantity** is computed from its own dark density (section 5); the sealed midplane rho_dark bands are printed beside
  it as reference only.
- The Oort limit rho_tot(R0, 0) is **NOT MEASURED** here (no slice below |z| = 0.2).

## 4. Error model

- Statistical: 200 bootstrap resamples over stars (density and kinematic samples resampled together, seed 2); the
  covariance of all MEASURED cells from the bootstrap.
- Systematics, each a fully correlated rank-1 term (shift vector delta_k over cells, CFG553 section 4):
  (a) parallax bias: re-run with the bias x 0 and x 2; delta = half their difference;
  (b) tilt: re-run with h_sigma = 2.5 and 5.0 kpc and with T = 0; delta = the largest |shift| from the primary,
      signed per cell as that run's shift;
  (c) north-south: K_z from z > 0 only and z < 0 only; delta = half their difference;
  (d) extinction mix: the tracer redefined by dereddened M_0 = M_obs - 2.0 x ebpminrp in [-1.0, 1.0] (stars with null
      ebpminrp dropped) with d_max = 5.0 kpc; delta = its shift from the primary;
  (e) latitude: |b| >= 30 deg; delta = its shift (on cells MEASURED in both);
  (f) window: half-width 0.4 and 0.6 kpc; delta = the largest |shift|.
- Model floor: K_z 5 % per cell in quadrature (CFG553's P1 floor). Scalars use sigma_m = sqrt(stat^2 + sum delta_k^2).

## 5. Predictions compared (all computed before any data, from frozen code, both footings)

All on CFG553's census baryons (McMillan17 B1, stars x s, s in [0.89503, 1.10497], five tabulated values, linear in s
between them) through CFG553's own `Pred` machinery executed read-only (the same baryon model as SB1's scorers and
KAP1). The lane's prediction script reproduces CFG553's sealed Kz11_R0 and 36-cell grid for RM-v, RM-phi, PD and NFW
to 1e-6 relative (check K1) before printing anything else.
- **Form B bracket (decision 2026-11-24b):** per footing, the union of the RM-v, RM-phi and PD census bands.
- **LCDM like for like: the halo predicted in advance**, LFL1's (SBP1_lcdm_inputs.json, pinned sha f20288d8...):
  M200 in {0.85, 1.01, 1.17, 1.38}e12, Dutton & Maccio 2014 concentration, Cautun+20 contraction on the census
  baryons, exactly LFL1's `nfw_M`, `c200`, `cautun_dm` and `baryon_profile` (copied; check K2 reproduces LFL1's
  halo_V to 1e-6). Its K_z = baryon K_z (CFG553 mix) + G M_dm(<r) |z| / r^3 (the contracted halo is spherical).
  Its band per quantity: the hull over the four masses and five s values. Footing-independent.
- **History (no weight for the adopted theory):** RM-v, RM-phi and PD each alone, and the NFW fitted to DR3 (CFG553's
  rival).
Outputs: `kzd1_predictions.json` and its sha256, committed before any DR4 row is queried.

## 6. Comparison rules and labels (per quantity x footing, never pooled; KZD1 lane labels)

d(m, B) = 0 if m is in band B, else the distance to the nearest edge in units of sigma_m; for the bracket, the
distance to the nearest of its three bands.
**Scalars** (MW11 K_z(R0, 1.1)/2 pi G; MW13 Sigma_true(<1.1), Sigma_dark(<1.1), rho_dark,slab):
1. **Form B, kill-only (11-24b rule):** "EXCLUDED (vertical)" if d(m, bracket) >= 3, else "NO VERDICT for form B".
   Never read as support.
2. **Like for like (LFL1's scalar rule, F = the bracket, L = the predicted halo):** BOTH EXCLUDED if d_F >= 3 and
   d_L >= 3; FORM B PREFERRED if d_F <= 2 and d_L >= 3; PREDICTED HALO PREFERRED if d_L <= 2 and d_F >= 3; else LEVEL.
   Printed beside it with F = RM-v alone (form B's in-plane reading).
3. **History:** CFG553's four labels for RM-v, RM-phi and PD each vs the fitted NFW.
**Vector** (MW12: the MEASURED subset of the 36 cells): chi^2_X(s) with the bootstrap covariance + rank-1 systematics +
5 % floor, minimised over s per model; p_X = chi^2 survival at N cells.
1. Form B kill-only: "EXCLUDED (vertical)" if all three readings have p < 0.0027, else "NO VERDICT for form B".
2. Like for like (LFL1's vector rule): chi^2_F = the smallest of the three readings' minima; chi^2_L = the best of the
   four masses; Delta = chi^2_L - chi^2_F; BOTH EXCLUDED if both p < 0.0027; FORM B PREFERRED if Delta >= 9; PREDICTED
   HALO PREFERRED if Delta <= -9; else LEVEL. Printed beside it with RM-v alone.
3. History: CFG553's vector rule per reading vs the fitted NFW.
**Robustness (each must hold or the label reads NOT DIAGNOSTIC, named by cause):** the two tracers (section 1) give
the same label; R0 in {8.122, 8.178, 8.275, 8.34} (re-run with that frame R0; cells re-mapped) gives the same label.

## 7. Checks before any DR4 number is read

- **K1** CFG553 sealed K_z values reproduced (section 5). **K2** LFL1's halo_V reproduced.
- **Twin T1 (recovery):** a mock disc of known K_z (CFG553's NFW B1_s1 field), double-exponential tracer (h_z 0.30 and
  0.90 kpc, 85:15 at the plane, h_R 2.6 kpc), sigma_z(z) from the exact vertical Jeans integral of that K_z, sigma_R =
  1.6 sigma_z, no tilt; drawn through the same selection, with DR4-like errors (parallax 0.02 mas, pm 0.02 mas/yr,
  RV 1.5 km/s), at least 3e5 tracer stars. Pass: on MEASURED cells the median |fractional bias| <= 3 %, and the
  recovered K_z(R0, 1.1) within 2 sigma_stat and 5 % of truth.
- **Twin T2 (tilt):** the same with <v_R v_z> = (sigma_R^2 - sigma_z^2) z / R and sigma_z^2 solved with the tilt term
  (three fixed-point iterations); pass as T1 with the primary tilt treatment, and the T = 0 run must differ.
- **Twin T3 (bite):** the estimator with the d<v_z^2>/dz term dropped (`KZD1_MUTATE=1`) must fail T1.
- **DR3 rehearsal:** the full pipeline on DR3 (gaiadr3.gaia_source, random_index < 25 % of the table, DR3 RV columns,
  the DR3 parallax offset), watermarked **REHEARSAL, NON-SCORING, NOT A RESULT**; labels are printed only to test
  the code path and carry no weight.
If K1, K2, T1 or T2 fails or T3 does not bite, the word is NOT READY and no DR4 label is printed (the numbers are
still reported as diagnostics).

## 8. Stated in advance

- Coverage: with |b| >= 20 deg and d <= 6.3 kpc, cells near the plane at R far from R0 are empty; the expected MEASURED
  set is about R 7-9 at 0.5 kpc, 6-11 at 1.1 kpc and 5-13 at 2.0 kpc. The outer cells MW12 cares about (R >= 12, low
  z), where PD and RM differ most, are mostly NOT MEASURED.
- The record already expects the vertical rows to be weak: at R0 the RM-v, RM-phi and NFW bands overlap
  (64.8-81.4 and 72.7-79.8 Msun/pc^2), and published DR2/DR3 values (about 66-72) sit inside or near them; only PD is
  separated. A kill of form B's bracket needs a value below about 64.8 - 3 sigma or above about 100.3 + 3 sigma.
- Every output is reported, whatever it says. A fail is checked as hard as a win.
