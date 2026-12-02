# DR4NZ1 frozen criteria: how much of the DR4 wide-binary excess is Gaia measurement noise?

POST HOC, INFORMATION ONLY. Statistical errors only. No registered label changes. No sentence in this lane may say the data
confirm, support or rule out a theory. This lane measures a property of the estimator (its response to Gaia measurement noise),
not a property of gravity. kappa = 1/2 FITTED; footings never pooled; nothing is adopted.

Committed ALONE, before any number is computed from the registered DR4 catalogue or from the per-star errors of its stars. Before
this commit the lane read only source code, the brief's quoted numbers, the CSV header (first two rows, for column format) and the
key names of the two per-star npz files.

## Inputs (read-only)

- Registered catalogue `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` (7,416 pairs).
- Per-star astrometry `real_research/data/widebinaries/dr4_extract/stage_A.npz` (parallax, parallax_error, pmra_error,
  pmdec_error, pmra_pmdec_corr, phot_g_mean_mag, source_id) and `stage_G_corr_primary.npz` (parallax_pmra_corr,
  parallax_pmdec_corr), joined by source_id.
- The frozen pipeline `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` (imported, never edited): `make_population`, `bin_medians`,
  `model_medians`, `fit_gamma`, `GRID`, `EDGES`, `VTCAP`, `ingest_csv` constants.
- DP8's registered r_b code `dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py` (imported, never edited):
  `model_population`, `sepbins_data` (boot 100, seed 5).
- The builder `prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py` (imported, never edited): `vt_error_mc`, `frozen_cuts`.
- For K2 only: the stage-F file and the cut-13 cones named in `G8_primary_build.json` / `neighbours_manifest_dr4.json`, via
  `dr4_ready_1/cones_cut13.py` (imported, never edited).

## Q1 (source reading, no numbers)

State exactly what the pipeline's model (`make_population` -> `vtilde_of` / DP8's `vt1`) includes as noise: proper-motion noise,
parallax noise in distance and separation, mass noise, line-of-sight separation, eccentricity. Quote lines.

## Noise model (Q2), conventions fixed here

Truth for pair i = the catalogue's own values: s_i (sep_kAU), d_i (d_pc), M1_i, M2_i, and the angle th_i = s_i[AU] / d_i[pc]
arcsec. Both stars sit at the true parallax p_i = 1000 / d_i mas (line-of-sight separation neglected in the truth; stated).

1. Newtonian orbit, the pipeline's population conventions: thermal f(e) = 2e, mean anomaly uniform (uniform in time), isotropic
   orientation (Om, w uniform, cos i uniform), semi-major axis density a^-1.6 on [1, 60] kAU, exactly the lines of
   `make_population`. vtilde_true = |v_sky| / sqrt(G M / s_proj) is scale-free, so each pair draws its orbit geometry from a pool
   of 4,000,000 unit-a orbits with u = s_proj / a, weighted by u^0.6 (the a^-1.6 density conditioned on s_proj = s_i) and
   restricted to 1 <= s_i / u <= 60 kAU. Check K0: this conditional sampler reproduces the median vtilde of a brute-force draw
   (the copied `make_population` orbit lines, selected in s windows 2-3, 7-10, 20-30 kAU) within 3 Monte Carlo errors. The sky
   velocity vector is rotated so that the orbit's projected separation lies along the catalogue's pa_deg (east of north); the
   true relative proper motion is Delta mu = v_sky / (4.74047 d_i / 1000), star 1 minus star 2.
2. Measurement noise, pair by pair: each star gets a draw from its own 3x3 Gaia covariance (parallax, pmra, pmdec; the three
   correlations as `vt_error_mc` builds them, i.e. stage_A's pmra_pmdec_corr and the corr file's parallax_pmra_corr /
   parallax_pmdec_corr), with the proper-motion rows and columns multiplied by the inflation factor f (Q4), parallax unscaled.
3. Observables exactly as the builder's `frozen_cuts` computes them: d1 = 1000/p1, d2 = 1000/p2, dist = (d1 + d2)/2;
   sep_au = (1000/p1) th; M_k = mass_of_MG(G_k - 5 log10(dist/10)) with G_k the star's catalogue magnitude (so the noiseless mock
   returns the catalogue masses); v_perp = 4.74047 |Delta mu_obs| dist / 1000. vtilde as `ingest_csv` computes it from
   (sep_kAU, v_perp_kms, M1 + M2) with the pipeline's constants.
4. No re-selection of mocks (no cut is re-applied; s moves by < 1 %), stated.
5. Mass-luminosity scatter is NOT measurement noise of the astrometry and is NOT in the primary model. Information variant MV:
   add 5.5 % Gaussian scatter per star (the builder's `vt_error_mc` value) to the true mass.
6. Common random numbers: the same orbit draws and the same unit normals are used at every inflation factor, for the boost twin
   and for the noiseless run, so differences between them are paired.

Realisations: R = 64 independent mock skies (seed 20261203 + r). With the same N as the data, one realisation scatters about as
much as the measured error, so the Monte Carlo error is about 1/8 of the measured error (required: <= 1/4; checked and reported).

## Statistics

(a) r_b per bin: DP8's `sepbins_data` (registered edges 2, 3, 5, 7, 10, 15, 20, 30 kAU; DP8's own model population) on each mock,
    mean over realisations = prediction; sigma_MC = SD / sqrt(R).
(b) gamma_inf per footing (canonical 9.36e-11, alt 1.13e-10): the frozen fit (`bin_medians` with boot 200, then `fit_gamma` on
    `GRID`) against the pipeline's model rebuilt exactly as `main()` builds it first (default_rng(20261216), make_population(3e6),
    model_medians canonical then alt). Information: the rebuilt model's fit to the real catalogue vs the registered 1.1375 / 1.1575
    (the bootstrap stream differs, so agreement within one grid step 0.0025 plus a few thousandths is expected, not required).
(c) Weighted mean r_b over the seven bins, inverse-variance weights from the measured errors (the same weights for data and mocks).

Splits (all from catalogue values, fixed before any number): mass halves at M_tot = 1.2535 Msun (low: M_tot < 1.2535); halves of
the pair's fainter-star G magnitude at its median; halves and terciles of the builder's sigma(vtilde) (from K2's reproduction;
if K2 fails as frozen, from the lane's own `vt_error_mc` call, stated). Per split: r_b per bin, weighted mean r_b, gamma per
footing, data vs Newton + noise.

## Q3 comparisons

measured - (Newton + noise) per bin and per half, in measured sigma; chi2 of the seven bins against Newton + noise with no free
parameter (measured errors; sigma_MC added in quadrature); residual gamma = gamma_hat(measured) - [gamma(N+noise) - gamma(N)].
Terciles of sigma(vtilde): measured weighted mean r_b and gamma-hat per tercile, with the Newton + noise prediction beside it.

## Q4 sensitivity

Proper-motion error inflation f in {1.0, 1.1, 1.3} (frozen set); information scan f in {1.5, 2, 3, 5}. "Reproduces the measured
bins" = chi2 (7 bins, no free parameter) with p > 0.05 AND both mass halves' weighted mean r_b within 2 measured sigma. Stated,
never adopted.

## Checks (must pass before any word)

- K1 (= twin T1, noise set to zero): (a) each bin's noiseless mean r_b within 3 sigma_MC + |delta_model,b| of zero, where
  delta_model,b = median(DP8 vt1) / median(the same population without its noise terms) - 1, the model's own built-in noise term
  (computed and reported); (b) the noiseless gamma (catalogue pairs) within 0.02 of the record's pipeline Newton value
  0.9919 canonical / 0.9794 alt (another lane: 0.9937).
- K2: the lane's per-pair sigma(vtilde) reproduces the builder's cut exactly: `vt_error_mc` called as the driver's stage G calls
  it (same idx2 pair set and order = the pairs passing every cut except A_V and vtilde error, builder seed), and (i) all 7,416
  catalogue pairs pass sigma <= 0.1 max(1, vtilde/2), (ii) the set passing A_V and the vtilde cut equals the 7,416 catalogue pairs.
  If idx2 cannot be rebuilt exactly, K2 is reported FAILED AS FROZEN with the reason, and the lane's own call is used for splits.
- K3: the seven measured r_b reproduced to four decimals (+0.0310, +0.0291, +0.0810, +0.0627, +0.0726, +0.0494, +0.1035).
- K0: the conditional orbit sampler check above.

Twins: T1 = K1. T2: noise doubled (f = 2 on proper motions AND parallax errors x 2) must raise the predicted (paired) r_b in every
bin. T3: a planted 5 % boost of the true velocity on top of noise must be recovered: paired r_b(boost + noise) - r_b(noise) within
[0.045, 0.060] in every bin (expected 0.05 (1 + r_b)). T3 is on r_b only (a constant boost is largely absorbed by the anchored
kappa in the gamma fit; its gamma shift is reported as information).

## Words (one per footing; r_b parts are footing-free and shared)

Let bias_g = gamma(Newton + noise, f = 1) - gamma(Newton, noiseless); excess_g = gamma_hat(measured) - gamma(Newton, noiseless);
bias_r = weighted mean r_b(Newton + noise) - weighted mean r_b(Newton, noiseless); excess_r = weighted mean r_b(measured) -
weighted mean r_b(Newton, noiseless).

- `NOISE EXPLAINS THE EXCESS`: at f = 1.0, every bin and both mass halves (weighted mean r_b) within 2 measured sigma of Newton +
  noise, AND residual gamma within 2 sigma_fit of the noiseless Newton gamma.
- `NOISE NEGLIGIBLE`: bias_g < excess_g / 5 AND bias_r < excess_r / 5.
- `NOISE EXPLAINS PART`: otherwise; state bias_g / excess_g and bias_r / excess_r.

Precedence: EXPLAINS THE EXCESS, then NEGLIGIBLE, then PART. No word is printed unless K0-K3 and T2, T3 pass; a failed check
prints NO WORD with the reason.

## Limits

At most 4 processes at nice 10, total memory < 20 GB. If the plan exceeds about 80 minutes: keep Q1, Q2 (bins and gamma, both
footings, mass halves) and Q3; report the rest NOT RUN.
