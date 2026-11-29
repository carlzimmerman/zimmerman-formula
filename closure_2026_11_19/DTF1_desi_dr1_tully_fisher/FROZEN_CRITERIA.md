# DTF1 FROZEN CRITERIA: the law's velocity at 0.4 R26 against DESI DR1 Tully-Fisher rotation velocities

Written before any DESI spectrum, SGA row or graded number was read (only table schemas, the paper's text and the
desitarget bit masks were looked at). TEST lane: adopts nothing, relabels nothing, edits no other lane or the
scorecard. Footings canonical a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2 (as in MDZ1 / SQM1), graded side
by side, never pooled. Cold dark energy is a gravitating field component; no particle is added. All units SI inside
the script.

## 0. Data route (and why it is a reconstruction)
- The paper (Douglass et al., arXiv:2512.03227v1, "The DESI DR1 Peculiar Velocity Survey: The Tully-Fisher Distance
  Catalog") says in its Data Availability section that figure data and example code "will be available on Zenodo upon
  acceptance". Checked 2026-11-19: arXiv has v1 only; no DESI DR1 public VAC directory for peculiar velocities
  (data.desi.lbl.gov/public/dr1/vac/dr1/ lists 33 VACs, none PV / TF); Zenodo searches (title "Tully-Fisher",
  "DESI DR1 Peculiar Velocity") find the DR1 FP catalogue README, the mock catalogues, the EDR TF figure data
  (record 19375692, 1,155 EDR galaxies, no identifiers in the velocity table) and an IFS-systematics package, but not
  the DR1 TF catalogue. **The authors' DR1 TF catalogue is not public.** (Note: the paper's catalogue has 10,262
  galaxies; the "2,929" in the lane brief does not appear in the paper.)
- The paper's method is fully specified on public DR1 data, so this lane **reconstructs** V(0.4 R26) itself:
  - R1 spectra: NOIRLab Astro Data Lab TAP, table `desi_dr1.zpix` (DR1 redshift catalogue): every row with a PV
    secondary bit: main `scnd_target` bits 43-48 (PV_BRIGHT_HIGH/MEDIUM/LOW, PV_DARK_HIGH/MEDIUM/LOW), sv3
    `sv3_scnd_target` bits 43-48, sv1 `sv1_scnd_target` bits 15-16 (desitarget targetmask yaml files, fetched from
    the desihub repo). Columns: targetid, survey, program, mean_fiber_ra/dec, z, zerr, zwarn, deltachi2, spectype,
    coadd_fiberstatus, zcat_primary.
  - R2 photometry and geometry: Data Lab `sga2020.ellipse` joined to `sga2020.tractor` on sga_id: ra, dec, pa, ba,
    sma_sb26 (= R26, arcsec), r_sma50, g/r/z_mag_sb26, group_mult, morphtype; tractor sersic, ebv, flux_w1, release,
    brickid, objid.
  - R3 centre redshifts: `desi_dr1.zpix` rows whose targetid is the SGA tractor source's targetid (desitarget
    encoding objid + brickid 2^22 + release 2^44), plus any PV-bit row within 1.5 arcsec of the SGA centre.
  - Gas prior (independent of DESI): xGASS representative sample on disk (`real_research/data/xgass/`,
    Catinella et al. 2018). Positive control: SPARC table 1 on disk (`real_research/data/SPARC_Lelli2016c.mrt`).
  - Downloads in `_external_data/dtf1_desi_tf/` (untracked); sha256 of every file printed by the script.
- If R1-R3 cannot be completed, or KA5 (reconstruction fidelity) fails, the word is NOT EVALUABLE.

## 1. Measurement (copied from the paper, Sect. III)
- Centre: spectype GALAXY, zwarn = 0, deltachi2 > 25, coadd_fiberstatus = 0; if several, the zcat_primary row.
- Off-centre fibre: PV-bit row, not within 0.1 R26 of the centre, at projected distance 0.3 <= r/R26 <= 0.5 and
  within 15 deg of the SGA major axis (position angle of the fibre offset vs SGA pa, mod 180); zwarn = 0,
  deltachi2 > 25, coadd_fiberstatus = 0. Nearest SGA galaxy in units of its R26 is the host.
- V' = c [(1 + z_off)/(1 + z_c) - 1]; V = |V'| / sin i; cos^2 i = ((b/a)^2 - q0^2)/(1 - q0^2), q0 = 0.2.
  Error: Redrock zerr with 7 km/s in quadrature, propagated.
- 10 < V < 1000 km/s; several fibres: all pairs Delta V / V_min < 5, then the inverse-variance mean. The radius
  used for the prediction is the mean measured projected r of the fibres used (not the nominal 0.4 R26), converted to
  the disc plane (on the major axis, projected = disc radius).
- No cut on V other than 10-1000 km/s (the paper's 70-300 km/s calibration cut selects on the dependent variable).

## 2. Sample (primary S0) and sample brackets
S0: SGA tractor sersic < 2; inclination i >= 45 deg (b/a <= 0.7211 with q0 0.2); 0.02 < z_c < 0.10; group_mult = 1.
Sample brackets (each replaces one S0 choice): S1 i >= 60 deg; S2 0.03 < z_c < 0.10; S3 groups included;
S4 R26 >= 15 arcsec (fibre smearing); S5 SGA morphtype begins with "S" (LEDA spiral).

## 3. Conversions (frozen)
- Distance: flat LCDM, Om 0.30, h = 0.70 primary (as SQM1); brackets h = 0.674, 0.73 and footing-native h
  (canonical 0.667, alt 0.806; SQM1's FOOT_H_NATIVE). D_L for luminosity, D_A for kpc per arcsec; heliocentric z.
- Photometry: SGA mags are AB; Galactic extinction R_g 3.214, R_r 2.165 times tractor ebv. No K-correction
  (z <= 0.1; disclosed). Internal dust: none on mass routes (colour-M/L relations absorb the dust vector, Bell 2003).
- Stellar mass routes (M route bracket): 
  - Bell (primary): log Ups_r = -0.306 + 1.097 (g - r) - 0.093 (Bell et al. 2003 Table A7, diet Salpeter to
    Chabrier -0.093; constants as transcribed in SQM1's sqm1_paper_numbers.csv), L_r from r_mag_sb26 with
    M_sun,r(AB) = 4.65 (SQM1 K6 SI check).
  - Zibetti: log Ups_r = -0.840 + 1.654 (g - r) (Zibetti et al. 2009 Table B1, Chabrier; same CSV).
  - W1: Ups_W1 = 0.6, L_W1 from tractor flux_w1 (AB nanomaggies -> Vega with -2.699), M_sun,W1(Vega) = 3.24
    (convention of CFG537 / p43). Galaxies with flux_w1 <= 0 dropped for this route only.
  g - r clipped to [0.0, 1.0].
- Gas (G bracket), M_gas = 1.33 M_HI x (1 + f_H2):
  - G1 (primary): xGASS galaxies with NUV-r < 4 (star-forming, matching disc galaxies selected by n < 2):
    weighted (xGASS `weight`) median of log(M_HI/M*) in 0.25-dex log M* bins over 9.0-11.5 (non-detections at their
    upper limits), straight line fit to the bin medians, applied at the galaxy's M* (extrapolated linearly below 9.0,
    capped at log(M_HI/M*) <= +1.0).
  - G2: the same for all xGASS galaxies (gas-poor edge).
  - G3: SPARC relation log(M_gas/M*) = -0.456 log M* + 4.19 (CFG17; gas-rich edge; M_gas already includes He,
    so 1.33 is not applied again).
  - G0: no gas.
  - f_H2 in {0 (primary, SPARC convention), 0.3}.
- Mass distribution: stellar thin exponential disc, h_d = r_sma50 / 1.678 (SGA r-band half-light semi-major axis);
  bracket h_d x {0.8, 1.0, 1.25}. Gas thin exponential disc, h_g = 2 h_d (primary), bracket 3 h_d. No bulge.
- Newton field at R: thin exponential disc, V_N^2 = 2 G M / h y^2 [I0 K0 - I1 K1](y), y = R/(2h), summed over the
  two discs; g_N = V_N^2 / R.
- The law (record's simple interpolation, SQM1 law "S", MDZ1 g_simple): g = g_N (1 + sqrt(1 + 4 a0/g_N)) / 2.
  Newton twin: g = g_N.

## 4. Statistic
Per galaxy, g_obs = V^2 / R. The mass-equivalent offset delta_M = log10 f, where f is the factor on the whole
baryonic mass (shape fixed) that makes the model return V at R. Analytic: law f = g_obs^2 / ((g_obs + a0) g_N);
Newton f = g_obs / g_N. delta_M > 0: the data need more mass than the estimate.
- A = median delta_M (bootstrap 1-sigma printed).
- B = slope of y = log M_need = log M_b + delta_M on x = log M_b, corrected for the error in x (BCES(Y|X) with known
  error: B = cov(x, y) / (var(x) - sigma_x^2) - 1), sigma_x = 0.15 dex primary, bracket {0.10, 0.20}.
  The law predicts A = 0 and B = 0 (no free parameter).
- Reported, not graded: robust scatter (1.4826 MAD) of delta_M and of Delta log V = log V_obs - log V_model; medians
  of delta_M in log M_b bins 8.5-9, 9-9.5, ..., 11-11.5; the classic BTFR (BCES bisector slope of log M_b on
  log V_obs and the offset median[log M_b - log(V_obs^4/(G a0))], which is NOT the law's prediction at 0.4 R26
  because the curve is not flat there); the number of galaxies in each step.

## 5. Words (per footing, and for the Newton twin with the same rule)
Tolerances: T_A = 0.20 dex (stellar M/L zero point 0.15, gas 0.1, distance 0.05, disc shape 0.05 in quadrature),
T_B = 0.15.
- As-published config P0 (S0, Bell, G1, f_H2 0, h 0.70, h_d x1, h_g 2 h_d, sigma_x 0.15):
  - PASSES if |A| <= 0.20 and |B| <= 0.15.
  - STILL FAILS if |A| > 0.40 or |B| > 0.30.
  - NO VERDICT otherwise.
- FRAGILE appended when the word changes in any configuration of the frozen grid: M route (3) x G (4) x f_H2 (2) x
  h (4) x h_d (3) x h_g (2) x sigma_x (3) x sample (S0-S5, 6) = 20,736 per footing. The fraction of the grid giving
  each word is printed.
- NOT EVALUABLE if the route fails, a known answer fails, or fewer than 500 galaxies survive S0.
- Power against Newton: the test separates the law from Newton only if the Newton twin is STILL FAILS (not FRAGILE)
  AND |A_law - A_Newton| > 2 T_A = 0.40 in every grid configuration. Otherwise the headline says "no power against
  Newton at 0.4 R26" (or "power only in part of the grid", with the fraction) and a law PASSES is reported as such
  but not counted as a discriminating pass.
- M/L power statement: the script prints, for the as-published config, the uniform stellar M/L shift (dex) that would
  move the law to A = 0 and the shift that would move Newton to A = 0; these are compared with a 0.1-0.2 dex M/L
  uncertainty in RESULT.md.

## 6. Known answers (stop before any word if one fails)
- KA1: canonical a0 = (c H0/2) sqrt(3 Om_L/(8 pi)), H0 67.4, Om_L 0.685, within 5e-4 of 9.3603e-11 (MDZ1 KA2).
- KA2: thin exponential disc: V_N^2 R/(G M) at R = 60 h within 1 % of 1; peak at R/h in [2.12, 2.20] with
  V_peak^2 h/(G M) in [0.380, 0.395].
- KA3: deep limit: law with a point-like mass (R = 300 h, M = 1e10 Msun): V^4/(G M a0) within 2 % of 1.
- KA4: SI: V = 200 km/s gives V^4/(G a0) = 1.288e11 Msun (canonical) within 0.5 %.
- KA5 (reconstruction fidelity, from the paper; not graded): (a) with the paper's own cuts (i > 20 deg, sersic < 2,
  any z, all quality cuts above) the reconstructed count is within [0.5, 1.5] x 10,262; (b) the paper-calibration-
  like subset (i > 45, 70 < V < 300, 0.03 < z < 0.10) has median log V in 2.18 +- 0.05; (c) an orthogonal fit of
  M_r (r_mag_sb26, MW dust, internal dust -0.90 (b/a - 1), D_L at h 0.7) on log V for that subset has slope in
  [-9.0, -5.5] (paper -7.22).
- KA6 (positive control, SPARC, same functions): Q <= 2, Inc >= 30, Vflat > 0: Ups_[3.6] = 0.5, M_gas = 1.33 MHI,
  h_g = 2 Rdisk, R = 5 Rdisk: law median delta_M (with Vflat) in [-0.15, +0.15] on both footings; Newton median
  delta_M > +0.25.
- KA7: xGASS G1 relation at log M* = 10: log(M_HI/M*) in [-1.2, -0.3].

## 7. Twins (as-published config, canonical)
- NULL (must not bite): V replaced by V_law(model) x 10^N(0, 0.06): law word PASSES with |A| < 0.03, |B| < 0.05.
- MUT (must bite): V replaced by V_Newton(model) x 10^N(0, 0.06): law word is not PASSES. If MUT does not bite, the
  test has no power against Newton and the law's word is reported as NO VERDICT (no power).
- Newton twin on the real data: the full grid, same words (section 5).

## 8. Hand estimate (before any number)
A typical sample galaxy (log V0 = 2.18, 151 km/s; M_b ~ 2.5e10 Msun, h ~ 3.5 kpc, R = 0.4 R26 ~ 6 kpc) has
g_obs ~ 1.2e-10 ~ 1.3 a0 and g_N ~ 0.6 a0: the law's boost lands near the observed speed (delta_M ~ 0 to +0.1)
and Newton is short by a factor ~1.4 in V (delta_M ~ +0.3). So the law should PASS or sit near the edge, Newton
should be NO VERDICT or STILL FAILS at high mass and fail harder at low mass (B < 0 for Newton). Separation law vs
Newton ~ 0.3 dex: comparable to the spread of the M/L routes (Bell vs Zibetti differ ~0.2-0.3 dex for blue discs),
so power against Newton is expected to be partial, carried more by B (the mass trend) than by A.

## 9. Limits (stated now)
Not the authors' catalogue: our reconstruction lacks their visual inspection, ML morphology, kcorrect and pair
averaging details; Redrock redshifts mix absorption and emission; inclinations are photometric; the disc model has no
bulge and no thickness; the gas is a statistical prior, not measured per galaxy; distances are Hubble-flow (peculiar
velocities 300 km/s are 3-10 % at these z). The prediction is the law applied to the thin-disc Newtonian field at a
point (algebraic RAR use), the record's convention.

## 9. Run
`python3 -I -B dtf1_fetch.py <lane_dir> <data_dir>` (downloads), then
`python3 -I -B dtf1.py <lane_dir> <data_dir> <mode>` with mode in {canonical, alt, NULL, MUT, KA}; outputs
`dtf1_<mode>.json` / `.out` in the lane dir. No git operation by this lane.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
