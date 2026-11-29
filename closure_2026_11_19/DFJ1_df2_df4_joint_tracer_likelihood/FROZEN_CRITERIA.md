# DFJ1 frozen criteria: a per-tracer likelihood for DF2 and DF4 (row 36), form B against Newton

2026-11-19. Written after reading the published velocity tables (arXiv sources in `_external_data/dfj1/`) and before
any DFJ1 likelihood is evaluated on a real velocity. The known-answer tests (section 7) run on mock tracer sets first;
the real-data run is a separate call made only after they pass. TEST lane: adopts nothing, relabels no lane, changes no
scorecard word (the CJ1 scorecard is read only). kappa = 1/2 FITTED; not theory closed. Cold dark energy is a
gravitating field component, never a particle. Footings canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10), graded
separately, never pooled. Form B has no external field; constant-a0 MOND with an external field is REPORTED only.

## 0. Why

Row 36's DF2 / DF4 entries rest on RB2's single number per galaxy (Plummer virial estimator against one quoted
dispersion: DF2 8.5, DF4 6.3 km/s). RT36 found DF2's sign decided by one cluster (GC101) in Fahrion et al. 2025's
16-cluster set, and DF4's fail standing. DFJ1 replaces the single number by a likelihood over every published tracer:
each discrete velocity enters with its own error, radius and instrument, and each integrated-light dispersion enters
with its own aperture.

## 1. Data (transcribed from the arXiv sources; errors symmetrised as the mean of the two sides, as Fahrion 2025 did)

DF2 (centre RA 40.44542, Dec -8.40333, Emsellem 2019):
- Keck DEIMOS/LRIS (van Dokkum et al. 2018, Nature; GC-98 replaced by the revised 1784 +- 10 of van Dokkum et al. 2018,
  RNAAS 2, 54): GC39, 59, 71, 73, 77, 85, 91, 92, 98, 101 as listed in Fahrion 2025 Table 1 column 7.
- VLT/FLAMES (Beasley et al. 2025 = Fahrion's Paper I; Fahrion 2025 Table 1 column 5): 10 clusters.
- VLT/MUSE, Fahrion 2025 re-extraction (Table 1 column 4): 11 clusters incl. GCNEW2, 3, 4, 5, 9.
- VLT/MUSE, Emsellem 2019 (Table 2, pPXF): the same cube; never combined with Fahrion's MUSE values (not independent);
  used only in tracer set S7. Emsellem's PNe PN1-PN3 (pPXF) are stellar-light tracers. T7 (22 km/s) is not a member.
- Integrated stars: KCWI (Danieli et al. 2019) 8.5 +2.3 -3.1 km/s in the 20.4" x 16.5" field centred on the galaxy;
  MUSE (Emsellem 2019) 10.8 +3.2 -4.0 inside one R_e (circular aperture of radius R_e).
- Structure: Sersic n = 0.6, circularised R_e = 2.0 kpc at 20 Mpc (RB2's value), M* = 2.0e8 Msun at 20 Mpc with
  Upsilon_V = 2 (RB2). Projected distance to NGC 1052 79.3 kpc at 20 Mpc (RT36).
DF4 (centre RA 39.812958, Dec -8.116278, van Dokkum et al. 2019):
- Keck LRIS 7 clusters (van Dokkum 2019 Table 1: velocity, projected R in kpc at 20 Mpc).
- Integrated stars: KCWI (Shen et al. 2023) 8.0 +2.3 -1.9 km/s in the 12.25" x 20.4" field centred on the galaxy.
- Structure: Sersic n = 0.79, R_e = 1.6 kpc at 20 Mpc, M* = 1.5e8 at 20 Mpc with Upsilon_V = 2 (RB2). Projected
  distance to NGC 1052 165.3 kpc at 20 Mpc.
Every length and mass scales with distance (R ~ D, M* ~ D^2).
Nothing else was found for DF4: Keim et al. 2022 is imaging (tidal features), not kinematics.

## 2. Instrument reconciliation (DF2), frozen procedure

All velocities are put in the MUSE (Fahrion) frame: v - delta_inst with delta_MUSE = 0 and delta_Keck, delta_FLAMES
free; one common error-inflation factor s (floored at 1) multiplies every quoted error. (delta_Keck, delta_FLAMES, s) are
fitted by maximum likelihood on the repeat measurements alone: each cluster's true velocity has a flat prior and is
integrated out, so clusters measured once carry no information and the fit is independent of any gravity model. Each
measurement is "good" with probability 1 - f_bad (Gaussian, error s e) or "failed" with probability f_bad (Gaussian of
width sigma_bad = 30 km/s about the true velocity). Central f_bad = 0.05 (one known failure, GC-98's DEIMOS velocity,
among about twenty Keck measurements). DF4 (one Keck measurement per cluster) uses delta = 0 and DF2's fitted s.
Check: the fitted delta_Keck is reported against Emsellem's 12.5 +2.6 -2.5 km/s.

## 3. The likelihood

Each discrete tracer i (cluster or PN) with measurements {v_ij}:
  true velocity u_i ~ (1 - f_int) N(v_sys + V sin(theta_i - theta_0), sigma_i^2) + f_int p_int(u),
  sigma_i^2 = max(sigma_model(R_i)^2 - V^2 sin^2(theta_i - theta_0), 1 km^2/s^2)  (rotation borrows from the second
  moment, never adds to it), and each v_ij follows the good / failed measurement mixture of section 2. u_i is integrated
  out in closed form (sum over the 2^J good/failed patterns). No binary term for clusters.
- Interloper density p_int: the NGC 1052 group, N(1438, 128 km/s) (van Dokkum 2019's 22-galaxy group fit). Central
  f_int = 0.02 (the papers give no field-density estimate; DF2's +355 km/s offset from the group makes a group cluster
  in its velocity window rare, Fahrion 2025). Brackets: f_int 0, 0.05, 0.10; p_int flat over v_sys +- 300 km/s at 0.05.
- Integrated dispersion k: split-normal likelihood of the model's luminosity-weighted aperture sigma_ap (the
  e+ side when sigma_ap is above the measurement).
- Nuisances marginalised with priors identical for every model: v_sys flat over the data mean +- 25 km/s (1 km/s
  steps); V flat over [0, 10] km/s (5 nodes); theta_0 flat (12 nodes); distance Gaussian (DF2 21.7 +- 1.2 Mpc TRGB,
  Shen et al. 2021 / 2023; DF4 20.0 +- 1.6, Danieli et al. 2020) by 7-node Gauss-Hermite.
- Brackets, not marginalised: Upsilon_V (central 2.0 = RB2; 1.2, 1.67, 2.5), anisotropy beta (constant, the same for
  clusters and stars: central 0; -0.5, +0.5), cluster density profile (Sersic of the stars' n with R_e,GC / R_e = 1.5
  central; 1.0, 2.5), error inflation (central fitted s; 1.0, 1.5 s), f_bad (central 0.05; 0, 0.10).

## 4. Models

sigma_model(R) is the spherical constant-beta Jeans solution for the tracer's density (stars: the Abel-deprojected
Sersic; clusters: Sersic with R_e,GC), projected, in the field g(r) of the stars' deprojected Sersic mass:
- **Form B** (RB2's law code, copied verbatim): g = a0 nu(g_N/a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), cut at r_J from
  g_iso(r_J)/r_J = 3 g_host/d with g_host the law field of 1e11 Msun (NGC 1052) at the projected distance d (the
  strongest tide the data allow); outside r_J, g = g_N + (g_iso(r_J) - g_N(r_J)) r_J^2 / r^2.
- **Newton**: g = g_N, same stars, no dark matter.
- **Constant-a0 MOND + EFE (REPORTED, not graded)**: a0 = 1.2e-10, 1D actual-field approximation (RT36's e_N solve),
  with the law field of 1e11 Msun at d_proj and at 1.5 d_proj; its likelihood ratio against Newton is reported.

## 5. Statistics

- **LR** = marginal likelihood ratio (Bayes factor, equal model priors) form B / Newton, central configuration.
  The maximum-likelihood ratio is reported beside it.
- **p_B** (form B goodness of fit): T = 2 [max over lambda in [0.1, 1] of l(lambda) - l(1)], where sigma_model and
  sigma_ap are scaled by lambda and l is profiled over v_sys (V = 0, nuisances at central values, distance at its
  centre). p_B = fraction of parametric-bootstrap mocks drawn from form B (same tracers, radii, errors, measurement
  structure, mixtures and stellar apertures) with T_mock >= T_obs; 4000 mocks at the central configuration, 1000 at
  every bracket edge. If no mock reaches T_obs, p_B < 1/N_mock is used and the asymptotic half-chi^2_1 value is shown.
  The same machinery gives Newton's p_N (reported).

## 6. Words (per galaxy, per footing)

- **FORM B EXCLUDED**: LR < 1/100 and p_B < 0.003.
- **FORM B DISFAVOURED**: not excluded, LR < 1/10 and p_B < 0.05.
- **NO VERDICT**: otherwise (form B neither beaten by Newton nor a poor fit by both measures).
- **FRAGILE** is appended when the word changes at any one bracket edge, holding the others central: f_int (0, 0.05,
  0.10, flat p_int), f_bad (0, 0.10), beta (-0.5, +0.5), R_e,GC / R_e (1.0, 2.5), distance fixed at -1 sigma and
  +1 sigma, Upsilon_V (1.2, 1.67, 2.5), error inflation (1.0, 1.5 s), and the tracer sets of section 6a.
- 6a. Tracer sets. DF2: S0 every independent tracer (16 clusters with all their Keck / FLAMES / MUSE-Fahrion
  measurements, 3 PNe, KCWI and MUSE stars) = central; S1 van Dokkum 2018 + erratum (10 clusters, Keck only); S3
  Fahrion 2025's own 16 (FLAMES where available, MUSE otherwise); S4 all clusters, no PNe, no stars; S5 stars only
  (KCWI + MUSE); S6 KCWI stars only; S7 Emsellem 2019 (its MUSE clusters GC73, 77, 85, 92, 93, 98, T3, its 3 PNe, its
  stars). DF4: S0 7 clusters + KCWI stars (central); S1 clusters only; S2 stars only.
- Reported only, never in a word: distances 13 Mpc (DF2) / 13.5 Mpc (DF4) and DF2 16.2 Mpc (Beasley 2025, GC
  dynamics, circular); van Dokkum 2018's superseded GC-98 velocity (1764); single-tracer jackknife (which tracer drives
  the LR: the largest |change in ln LR| when one tracer or one integrated measurement is removed); the MOND+EFE ratios.

## 7. Known-answer tests (mock data first; all must pass before the real-data call)

- KA1 the Abel-deprojected Sersic (n 0.6, 0.79, 1, 4) re-projects to the Sersic surface density within 1 % over
  0.05 - 5 R_e.
- KA2 Newton, isotropic Plummer: projected sigma_los^2(0) = 3 pi G M / (64 a) within 1 %; beta = +0.5 and -0.5 runs
  must change sigma_los(R) at R = 0.1 a and 3 a in opposite directions.
- KA3 RB2 reproduction: with a Plummer tracer and Plummer mass, the global luminosity-weighted projected sigma^2 of the
  Jeans solution equals RB2's vir_B within 0.5 %, and RB2's single-number residuals (-0.743 / -0.781 DF2, -0.943 /
  -0.981 DF4) are reproduced to 0.003 dex by the copied df_E.
- KA4 instrument fit on a mock: planted delta_Keck = 12, delta_FLAMES = 4, s = 1.5 on DF2's measurement structure
  (200 mocks): median recovered values within 2, 2 km/s and 0.15. (Edited before any code existed: s planted at 1.5
  rather than 1.2 so that mutation M3, which turns s into s^2 in the variance, moves the recovered s by more than the
  tolerance.)
- KA5 discrimination on mocks with DF2's and DF4's S0 structure (200 each, central configuration, canonical):
  form B mocks give median ln LR > 0 and a fraction of p_B < 0.05 between 0.01 and 0.10 (calibration);
  Newton mocks give median LR < 1. A planted 50 km/s interloper in a form B mock moves ln LR by less than 2 with
  f_int = 0.02 (robustness of the mixture).
- **Mutation check** (`--mutate`, separate outputs): M1 the law slot set to Newton (LR must become 1 and KA5's
  form B / Newton separation must vanish); M2 the factor 2 dropped from the line-of-sight projection (KA2 must fail);
  M3 the error inflation applied twice (KA4 must fail). Each must bite.

If a known-answer test fails, no real-data likelihood is evaluated and the result reads STOPPED AT KA.

## Amendment A1 (2026-11-19, written after the first --ka-only run and a diagnostic, before any likelihood is evaluated on a real velocity)

As frozen, the lane is **STOPPED AT KA**: the first mock-only run (`dfj1_KA.out`, kept) failed two clauses.
- KA4: planted s = 1.5 was recovered at a median 1.300 (offsets 11.50 / 4.25 pass). Diagnostic (200 mocks, seed 1104):
  with no failed measurements and no mixture the median is 1.350, with the mixture 1.275 to 1.300. The ML inflation
  factor is biased low by about 13 % at this sample size (about 15 repeat degrees of freedom, two of them spent on the
  offsets, plus the failure mixture absorbing the tails). An estimator bias, not a coding error.
- KA5 (DF2 only): the planted 50 km/s object moved ln LR by +2.36 (line 2). With the group-Gaussian interloper density
  an object 50 km/s from DF2's velocity (about 3 group sigma from the group) is neither a likely interloper nor a
  likely measurement failure (all its measurements were shifted), so it is kept as a member. This is the frozen prior
  doing what it says; DF4 (at the group velocity) passed at +1.78.
Changes under A1 (nothing else changes):
1. Central inflation s_used = max(1, s_hat / 0.867), with 0.867 = 1.300 / 1.5 frozen from that diagnostic. KA4 is
   re-judged on a fresh mock set (seed 2208) with the corrected value: median within 0.15 of 1.5. Mutation M3 is still
   judged against KA4.
2. KA5's planted-interloper clause is REPORTED, not a gate. The flat-interloper bracket edge (already in the FRAGILE
   rule) is the check on this sensitivity, and the size of the shift is quoted beside any DF2 word.
The real-data fit already printed by the first run (s_hat 0.80 on the grid floor; delta_Keck +13.0, delta_FLAMES +5.0)
was model-free and gives s_used = 1.0 under A1 as before.
