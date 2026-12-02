# DR4NZ1 result: how much of the DR4 wide-binary excess is Gaia measurement noise?

POST HOC, INFORMATION ONLY. Statistical errors only. No registered label changes. Nothing here says the data confirm, support or
rule out a theory. This lane measures how the estimator responds to Gaia measurement noise; it measures nothing about gravity.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (9f3058983f). Code: `nz1_k2_sigma_vt.py` (K2), `nz1_run.py` (mocks, R = 64),
`nz1_aggregate.py` (checks, tables, words), `nz1_plx_check.py` (departure D2). Outputs: `nz1_k2.json`, `nz1_results.json` / `.out`,
`nz1_plx_check.json` / `.out`. Scratch (git-ignored): `real_research/data/widebinaries/dr4_extract_bulk/nz1/`. The full run takes
under 2 minutes on 4 processes.

## Words (frozen rule)

| footing | word | bias / excess in gamma | bias / excess in weighted mean r_b |
|---|---|---|---|
| canonical | **NOISE NEGLIGIBLE** | +0.0086 / +0.1418 = 0.061 | +0.0020 / +0.0432 = 0.046 |
| alt | **NOISE NEGLIGIBLE** | +0.0084 / +0.1634 = 0.052 | +0.0020 / +0.0432 = 0.046 |

The stated Gaia DR4 errors, propagated pair by pair, account for about 5 % of the excess. They do not explain why the excess is
larger for low-mass pairs. Newton + noise predicts a low-minus-high difference of +0.003 +- 0.002, and the data give +0.063 +- 0.019.

## Q1: what the frozen pipeline's model includes

The model (`make_population` -> `vtilde_of`, and DP8's `vt1`, which is the same population) does include Gaia noise, but
only as a generic, magnitude-based model:

- **Proper motions: included, generic.** `spm = np.sqrt(sigma_pm(G1, dr4)**2 + sigma_pm(G2, dr4)**2)` (l. 264);
  `npmx, npmy = spm*rng.standard_normal(N), spm*rng.standard_normal(N)` (l. 270); added after the boost,
  `vX = (gam*pop['pmx'] + pop['npmx'])*...` (l. 284). sigma_pm comes from a G-magnitude table (Lindegren+2021 DR3 values x 0.372,
  l. 200-205). It is isotropic, uncorrelated, and not the pair's own errors. For the catalogue's stars, the real DR4 errors have a
  median of 0.0067 mas/yr. The table gives 0.0063 at the same G, and the median ratio real/table is 0.92. So the model's noise
  level is close to the real one.
- **Parallax / distance: included, generic.** `splx = 1/np.sqrt(sigma_plx(G1, dr4)**-2 + sigma_plx(G2, dr4)**-2)` (l. 265);
  `d_obs = 1000./(plx + splx*rng.standard_normal(N))` (l. 267); `s_obs = s_proj*(d_obs/d)` (l. 271). d_obs scales v_perp (l. 284).
  Parallax-proper-motion correlations are not modelled. The builder uses d = (1000/p1 + 1000/p2)/2 and s from the primary's
  parallax, and the model does not.
- **Mass: 5 % Gaussian, not via distance.** `M_obs = Mt*(1 + 0.05*rng.standard_normal(N))` (l. 272).
- **Line-of-sight separation and eccentricity: full 3-D Kepler orbits.** Thermal `e = np.sqrt(rng.uniform(0, 1, N))` (l. 235),
  mean anomaly uniform in time (l. 238), isotropic orientation (l. 247-251), projection `s_proj = np.hypot(r3[0], r3[1])  # z = LOS`
  (l. 259). Not modelled: the perspective term (systemic motion x line-of-sight distance difference) and any per-pair error.

So the registered r_b and gamma are already measured against a noise-convolved Newtonian model. This lane asks what remains when
each pair's real error budget replaces the generic one.

## Q2/Q3: measured vs Newton + noise (inflation 1.0, R = 64)

Mocks use the catalogue's own pairs (s, d, masses, PA, G magnitudes), the pipeline's orbit conventions conditioned on each pair's
s, and each star's 3x3 covariance (parallax, pmra, pmdec, with three correlations). Observables are computed as the builder
computes them. r_b uses DP8's registered code. The noise bias is paired against the noiseless mocks.

All pairs, r_b per bin:

| s (kAU) | n | measured | Newton noiseless | Newton + noise | noise bias | pull |
|---|---|---|---|---|---|---|
| 2-3 | 2286 | +0.0310 +- 0.0164 | +0.0012 | +0.0023 +- 0.0019 | +0.0011 | +1.73 |
| 3-5 | 2215 | +0.0291 +- 0.0155 | +0.0011 | +0.0028 +- 0.0017 | +0.0017 | +1.69 |
| 5-7 | 1052 | +0.0810 +- 0.0254 | +0.0078 | +0.0089 +- 0.0026 | +0.0011 | +2.82 |
| 7-10 | 846 | +0.0627 +- 0.0280 | -0.0031 | +0.0014 +- 0.0026 | +0.0045 | +2.18 |
| 10-15 | 619 | +0.0726 +- 0.0401 | -0.0130 | -0.0081 +- 0.0036 | +0.0049 | +2.01 |
| 15-20 | 262 | +0.0494 +- 0.0643 | -0.0055 | +0.0011 +- 0.0059 | +0.0065 | +0.75 |
| 20-30 | 136 | +0.1035 +- 0.0839 | -0.0031 | -0.0017 +- 0.0063 | +0.0014 | +1.25 |

chi2 of the 7 bins against Newton + noise, with no free parameter: 24.7, p = 8.5e-4. Weighted mean r_b: measured +0.0438 +- 0.0092;
Newton + noise +0.0026; noise bias +0.0020.

By split (weighted mean r_b over the 7 bins; chi2 of 7 bins against Newton + noise):

| split | n | measured | Newton + noise | noise bias | pull | chi2 (p) |
|---|---|---|---|---|---|---|
| mass low (< 1.2535 Msun) | 3708 | +0.0769 +- 0.0138 | +0.0036 | +0.0025 | +5.29 | 34.0 (1.7e-5) |
| mass high | 3708 | +0.0140 +- 0.0124 | +0.0006 | +0.0015 | +1.07 | 5.4 (0.61) |
| fainter-star G <= median (bright) | 3708 | +0.0240 +- 0.0122 | +0.0005 | +0.0008 | +1.92 | 12.9 (0.074) |
| fainter-star G > median (faint) | 3708 | +0.0743 +- 0.0135 | +0.0051 | +0.0038 | +5.12 | 34.1 (1.6e-5) |

Per-bin rows for every split are in `nz1_results.out`. The low-mass half is above Newton + noise in all 7 bins (pulls +1.3 to
+2.5). The high-mass half is within 2 sigma in all 7.

gamma_inf through the frozen fit. The model was rebuilt exactly as `main()` builds it; the rebuilt-model refit of the data gives
1.1375 / 1.1525, against the registered 1.1375 / 1.1575 (only the bootstrap stream differs):

| footing | Newton noiseless (SD) | Newton + noise (SD) | noise bias | registered gamma-hat | residual = gamma-hat - bias |
|---|---|---|---|---|---|
| canonical | 0.9957 (0.038) | 1.0043 (0.036) | +0.0086 +- 0.0021 | 1.1375 +- 0.0475 | 1.1289 = +2.80 sigma_fit above 0.9957 |
| alt | 0.9941 (0.036) | 1.0026 (0.036) | +0.0084 +- 0.0019 | 1.1575 +- 0.0487 | 1.1491 = +3.18 sigma_fit above 0.9941 |

gamma per half (data | Newton + noise): mass low 1.1950 / 1.1850 | 1.0085 / 1.0096; mass high 1.0375 / 1.0775 | 0.9964 / 0.9982;
G bright 1.1375 / 1.1575 | 0.9969 / 0.9997; G faint 1.0975 / 1.0950 | 1.0097 / 1.0072 (canonical / alt). The noise bias in gamma
is largest in the faint half (+0.015 / +0.016), and that half's gamma-hat is not the larger one.

### The frozen sigma(vtilde) tercile test is not diagnostic (selection on the statistic)

Splits on the builder's sigma(vtilde) give these measured weighted mean r_b: terciles -0.129 +- 0.012 / +0.165 +- 0.015 / +0.194 +- 0.016,
halves -0.061 / +0.181. gamma-hat in the upper splits sits on the grid floor 0.900, so the fit breaks down there. Newton + noise
predicts about 0 for every one of these splits. This is not a noise trend. The builder's sigma(vtilde) grows with the pair's own
observed vtilde (Spearman 0.27 on the catalogue), because the distance and line-of-sight terms of `vt_error_mc` scale with vtilde.
A split on it therefore selects on the statistic. The mocks split on the catalogue's fixed sigma and do not reproduce that
selection. The frozen test is reported as run and is read as not diagnostic.

### Departure D1 (post result, information only): a noise index that does not use the observed velocity

eta = (per-component relative proper-motion error) x 4.74047 d / v_circ, built from the errors, d, s and M only. Its Spearman with
vtilde is 0.08.

| eta tercile | measured weighted mean r_b | Newton + noise | noise bias | pull | gamma-hat canonical / alt (data) |
|---|---|---|---|---|---|
| low (eta <= 0.014) | -0.0000 +- 0.0137 | +0.0010 | -0.0003 | -0.08 | 1.0375 / 1.1025 |
| middle | +0.0285 +- 0.0173 | +0.0023 | +0.0010 | +1.51 | 1.0775 / 1.0925 |
| high (eta > 0.031) | +0.1167 +- 0.0162 | +0.0029 | +0.0048 | +7.02 | 1.0600 / 1.0550 |

The r_b excess grows strongly with the pair's noise-to-signal ratio. The stated errors predict at most +0.005 of that growth. In the
gamma fit the excess behaves like a level shift: the anchored kappa absorbs it, and gamma-hat shows no trend with eta. eta goes as
1/v_circ at fixed error, so this pattern fits any additive velocity that does not scale with v_circ. Underestimated proper-motion
noise would give it. So would contamination by unseen companions. This lane cannot tell the two apart.

### Departure D2 (post result, information only): are the formal DR4 errors right?

For a bound pair the two parallaxes agree to about 1e-3 mas, so z = (p1 - p2)/sqrt(e1^2 + e2^2) should have unit width. The
measured robust width is 1.073 +- 0.015 (all pairs). By split it is 1.056 to 1.082 for the mass and G halves and 1.100 / 1.080 / 1.037
for the eta terciles. That is a uniform underestimate of about 7 % in the parallax errors, with no trend toward high eta. The
proper-motion errors cannot be checked this way.

### Departure D3 (post result, information only): the perspective terms

The perspective terms are not measurement noise, and neither the pipeline's model nor the builder's v_perp includes them. They
are: the systemic proper motion seen at two distances (the stars sit z/2 either side of d, with z taken from each mock orbit), and
the radial velocity seen from two directions (v_r x the separation angle). mu_sys is star 1's measured proper motion. v_r is the
mean of the available RVs (96.2 % of pairs); 0 is used otherwise. On top of the f = 1 noise they add -0.0002 to +0.0108 to r_b,
rising with s (20-30 kAU: +0.011). Weighted mean r_b goes from +0.0026 to +0.0042, and gamma rises by +0.0118 / +0.0116. The
effect is about the same in both mass halves (+0.0062 / +0.0018 in total with noise) and in every eta tercile. Noise plus
perspective together make up about 8 % of the r_b excess ((0.0042 - 0.0006) / 0.0432) and 14 % / 12 % of the gamma excess
(canonical / alt: (1.0161 - 0.9957) / 0.1418 and (1.0141 - 0.9941) / 0.1634).

## Q4: proper-motion error inflation (stated, not adopted)

| f (PM errors x f) | weighted mean r_b | chi2 7 bins (p) | mass-low / mass-high pulls | reproduces? |
|---|---|---|---|---|
| 1.0 | +0.0026 | 24.7 (8.5e-4) | +5.29 / +1.07 | no |
| 1.1 | +0.0031 | 24.2 (1.1e-3) | +5.25 / +1.05 | no |
| 1.3 | +0.0042 | 22.9 (1.8e-3) | +5.11 / +0.99 | no |
| 1.5 (information) | +0.0055 | 21.5 (3.1e-3) | +4.94 / +0.93 | no |
| 2 (information) | +0.0097 | 17.7 (0.014) | +4.48 / +0.76 | no |
| 3 (information) | +0.0206 | 9.2 (0.24) | +3.29 / +0.28 | no (mass-low half) |
| 5 (information) | +0.0510 | 2.4 (0.94) | -0.01 / -1.11 | yes |

gamma noise bias at f = 1.1 / 1.3 / 2 / 3 / 5: +0.010 / +0.012 / +0.025 / +0.049 / +0.127 canonical, and
+0.010 / +0.013 / +0.028 / +0.053 / +0.133 alt. No factor in the frozen set reproduces the bins. Only a proper-motion error about
5 times the stated value would do it. D2 finds the parallax errors underestimated by about 7 %. Information variant MV (5.5 % mass
scatter per star) changes r_b by less than 0.001.

## Checks and twins

- Copy identity: the lane's copy of `make_population` reproduces the pipeline's arrays bit for bit, and reproduces DP8's model
  population bit for bit. PASS.
- K0: the conditional orbit sampler matches brute-force medians at 2-3 / 7-10 / 20-30 kAU (z -0.79 / -2.06 / -0.61). PASS.
- K1 / T1 (noise zero): r_b per bin +0.0012, +0.0011, +0.0078, -0.0031, -0.0130, -0.0055, -0.0031, each within 3 sigma_MC +
  |delta_model|. delta_model is the DP8 model's own built-in noise term, +0.001 to +0.009. Noiseless gamma 0.9957 / 0.9941 vs the
  record's 0.9919 / 0.9794, within 0.02. PASS.
- K2: the builder's stage G was rebuilt exactly. It takes the 8,769 cut-13 candidates, removes 19 cones-literal flags (the build
  record says 19), and calls `vt_error_mc` with the builder's default seed on the 8,750 pairs in stage-F order, so the random
  stream is the builder's own. None of the 7,416 catalogue pairs fails sigma <= 0.1 max(1, vtilde/2). The set passing A_V plus the
  vtilde cut equals the catalogue exactly (7,416; 475 vtilde-cut rejections, matching the build's cut flow). PASS.
- K3: the seven measured r_b are reproduced to 4 decimals. PASS.
- T2 (noise x 2 on PM and parallax): the paired r_b rises in every bin (+0.004 to +0.015). PASS.
- T3 (planted 5 % boost): the paired shift is +0.0493 to +0.0503 in every bin. PASS. Its gamma shift is -0.0005 / -0.0006, which
  is information: the anchored kappa absorbs a constant boost.
- Monte Carlo error: at most 0.114 of the measured error per bin; 0.0045 / 0.0046 in gamma (<= 1/4 sigma_fit). PASS.

## What was not done

- Mocks are not re-selected by the catalogue cuts. Noise moves s by less than 1 %.
- The proper-motion errors were not checked empirically (D2 covers parallax only).
- Contamination is not modelled; that belongs to the contamination / sigma_sys and VET1 lanes.
- Nothing was pushed.
