# DR4OF1 frozen criteria: anatomy of the flat DR4 wide-binary velocity offset

**POST HOC, information only.** No registered word changes: the 250 pc DR4 wide-binary labels and DR4CS1 stay UNDECIDED on
both footings. Nothing is adopted. kappa = 1/2 FITTED. Statistical errors only unless a systematic is stated. Canonical
(a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never pooled. No sentence written by this lane says data confirm,
support, rule out or close anything. No network, no new data. Written and committed alone, before any script of this lane
exists and before any number of this lane is fitted.

## 0. Disclosure (what was seen before freezing)

The author read, before writing this file: DR4SX1 `RESULT.md` (close-pool excess +0.038 +- 0.006 at 0.3-2 kAU, mid +0.055,
the per-bin table, RUWE thirds: the excess sits mostly in the top-RUWE third), DR4EC1 `RESULT.md` (alpha = 1.39 +- 0.06 close,
1.37 wide; offset +0.069 / +0.083 at that alpha), DR4JM1's one-line summary (flat k = 1.038 +- 0.005 besides companions),
DR4CS1 `RESULT.md` summary (shell r_b +0.089 +- 0.011, near = far, kappa 1.067 / 1.069), RPC1 (1.06-1.07 at 50-400 AU),
BMS1 (dynamical masses 4 % below the chain's relation), DR4NF1 (+-0.044 mas moves gamma by <= 0.02), the DR4CS1 RUNBOOK and
the code of DR4SX1 (`sx1_run.py`), DR4CS1 (`cs1_mocks.py`) and DR4NF1 (`nf1_common.py`, `nf1_data.py`, `nf1_mocks.py`). No
per-pair fit of the six terms below has been run by anyone to the author's knowledge. The cell layout, terms, thresholds and
twins below were chosen knowing those summaries.

## 1. Samples (read-only)

- **U**: DR4SX1's sample U (`real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv`), d < 250 pc, restricted
  here to 0.3 <= s < 30 kAU (the 216 pairs at 30-100 kAU are left out, as the task names 0.3-30 kAU). Star columns (errors,
  G, bp_rp, RUWE, pm, RV) from `dr4_extract/stage_A.npz` and `stage_G_corr_primary.npz`, as DR4SX1 reads them.
- **S**: DR4CS1's registered shell catalogue R (250-500 pc, 2-30 kAU): non-velocity columns from
  `dr4cs1_post/aug/wide_binaries_cs1_shell_aug.csv`, velocities from `dr4cs1_shell/sealed/..._sealed_velocity.csv` (unsealed
  on 12-03; read as DR4NF1 reads them), star columns from the shell's side extract `stage_A.npz` / `stage_G_corr_primary.npz`.
- Data vtilde: `v_perp * 1e3 / sqrt(G M_tot / s)` with the catalogue's s, M1, M2 (DR4NF1's `obs`; for U, `wbp.ingest_csv`).

## 2. Newton reference skies (conditioned, own seeds)

- R = 32 conditioned Newton skies per sample, seeds 20261206000 + k (U) and 20261206100 + k (S). Orbit pool: DR4SX1's
  `orbit_pool_x` maths with a **uniform-e** law (4,000,000 orbits), kept with each orbit's e. Conditioning as each sample's
  own chain does it: U by DR4SX1's `cut_ok` (its 0.3-100 kAU separation window), S by DR4CS1's `cut_mask` (dwin 250-500 pc)
  plus `vt_cut_pass` (cut 15). Rejection redraws <= 25 rounds. Perspective on (U: measured systemic pm + RV or the velocity
  model, as DR4SX1; S: DR4CS1's `mock_core`).
- Each sky stores, per pair: the orbital relative velocity (km/s, E/N), the noise part of the proper-motion difference, the
  perspective part, the measured distance, s and M_tot of the mock, the orbit's e, and fixed random numbers for terms (b)/(d).
- **Eccentricity law** p(e) ~ e^alpha is applied by importance weights w = (alpha + 1) e^alpha on the uniform-e skies
  (DR4EC1's K7 route). Baseline alpha = 1.39 (DR4EC1); variant alpha = 1 (thermal).
- Approximation (stated): the terms of section 3 are applied to the stored components after conditioning; conditioning is not
  redone per parameter value.

## 3. The six terms (functional forms; each acts on the mock skies)

The mock's observed relative proper motion is dmu = -(v_orb_eff)/(4.74047 d/1000) + dmu_persp + (1 + eta) dmu_noise + dmu_b,
and vtilde = 4.74047 |dmu| dist / 1000 * 1e3 / sqrt(G M_tot / s) * c_i(delta).

- **(a) mass-scale error** (velocity scale constant in distance, separation, magnitude): v_orb_eff = (1 + a) v_orb. A mass
  scale error eps gives a = sqrt(1 + eps) - 1. Variant (a_M): 1 + a + a_M ln(M_tot / median M_tot) (mass dependence); variant
  (a_C): 1 + a + a_C (bp_rp_primary - median) (colour dependence). Information variants only.
- **(b) additive proper-motion-difference systematic**: dmu_b = sigma_b * (z1, z2), z ~ N(0, 1) per axis per pair, sigma_b in
  mas/yr >= 0 (an added velocity 4.74 d sigma_b per axis: its share grows with distance and with separation). Gaia DR4's
  small-angular-scale proper-motion correlations are cited from memory (PROVISIONAL): of order 0.01-0.03 mas/yr in DR3 at
  degree scales; no number of that kind enters the fit.
- **(c) parallax zero-point shift** delta (mas, signed; parallax_true = parallax_obs - delta): the mock's vtilde is
  multiplied by c_i(delta) = (d_obs / d_true)^1.5 * sqrt(M(d_true) / M(d_obs)), masses from `wbp.mass_of_MG` at each
  distance (grows with distance, independent of separation).
- **(d) hidden companions**: pair i carries a companion if u_i < p_i, with p_i = RUWE_max percentile rank inside its sample
  (mean 1/2; linked to RUWE). A companion pair gets an added velocity sigma_d (km/s per axis, >= 0) AND its orbital velocity
  scaled by sqrt(1 + mu) (the companion's added mass, mu in [0, 1.5]). Variant (d_L): p_i = over-luminosity rank (the
  primary's M_G residual below the sample's running median M_G in bp_rp, 20 colour bins), information only.
- **(e) eccentricity law**: alpha free (single-term fit: alpha free, everything else Newton). In all other fits alpha is fixed
  at 1.39 (baseline) and, as the variant, at 1 (thermal).
- **(f) unmodelled measurement noise**: eta >= -0.5 scales each pair's own noise vector.

## 4. Statistic and fit

- Cells: U: separation 0.3-0.5, 0.5-1, 1-2, 2-5, 5-10, 10-30 kAU x distance tercile (inside U) x RUWE_max tercile (inside
  U) = 54 cells; S: separation 2-5, 5-10, 10-30 kAU x distance tercile x RUWE tercile = 27 cells.
- Cell excess: r = median(data vtilde < VTCAP) / weighted median(mock vtilde < VTCAP over the R skies) - 1. Data error: 200
  bootstrap resamples (seed 20261206900) of the data median; mock error: SD of the per-sky medians / sqrt(R) at the baseline,
  added in quadrature. chi2 over cells; minimiser Nelder-Mead from a fixed start grid, errors from the profile Delta chi2 = 1.
- Fits: Newton (alpha 1.39); each single term alone; every combination of two and three terms; all six; on U, on S and
  jointly (U + S), each at alpha = 1.39 and (information) alpha = 1.
- **Residual flat offset rho(M)** of a model M = the fitted a of term (a) added on top of M (constant (a) being the flat offset
  itself). rho0 = rho(Newton) = the flat offset before any term.
- Model ranking: AIC = chi2 + 2 k (k = free parameters). Likelihood margin between models = Delta chi2.

## 5. Words (joint fit U + S at alpha = 1.39; U and S reported separately as information)

- **OFFSET IDENTIFIED**: a single term X other than constant (a), or a named combination C of terms without constant (a),
  leaves |rho| < 2 sigma_rho, and its chi2 is lower than every other single term's (other than X / C's members) by
  Delta chi2 >= 9 after AIC penalty (2 per extra parameter).
- **OFFSET PARTLY IDENTIFIED**: not the above, but the best model without constant (a) (lowest AIC) has |rho| <= |rho0| / 2.
- **OFFSET NOT IDENTIFIED**: otherwise. If constant (a) alone is the best single term, the offset is described as "equivalent
  to a mass-scale error of eps = (1 + a)^2 - 1", which a velocity fit cannot tell from an unexplained flat offset; it can be
  told apart only through a_M or a_C (>= 3 sigma), reported as information.
- The footing enters none of the fits (all terms act on Newtonian mocks). Information rows per footing: the frozen gamma fit
  (`cs1_harness.gamma_fit`) on S and on U's 2-30 kAU part with the data vtilde divided by the best model's flat factor.

## 6. Re-measured rise with separation

On U: weighted mid pool (2-30 kAU bins) minus weighted close pool (0.3-2 kAU bins) of r_b against (i) Newton alpha = 1.39 and
(ii) the best nuisance model of the joint fit (lowest AIC without constant (a), then with it), DR4SX1's edges and pooling
(inverse-variance over bins).

## 7. Twins (mock skies with seeds 20261206500 + j, NOT among the R skies, drawn from a pool built directly at alpha = 1.39,
## conditioned like the data; each read through the full fit)

- **T_a** a = +0.06; **T_b** sigma_b = 0.05 mas/yr; **T_c** delta = +0.10 mas; **T_d** sigma_d = 0.30 km/s, mu = 0.3;
  each planted alone on both samples. PASS for each: the planted term has the lowest single-term chi2 (the diagonal of the
  4 x 4 confusion matrix, terms (a)-(d) fitted one at a time on each planted sky) and its fitted size is within 3 sigma of
  the planted one. Confusion matrix reported in full (rows planted, columns best single term).
- **T_N** Newton sky: PASS if |rho0| < 2 sigma and no single term improves chi2 by >= 9.
- **T_M** mutated subset: on a Newton sky, vtilde x 1.15 for the pairs whose fainter star is in the faintest quarter (G);
  CAUGHT if the post-fit residual table against fainter-star G shows the faintest quarter >= 3 sigma off, or the best model's
  chi2 p < 0.01.
- The twins test the fit machinery, not the importance-weight approximation directly; that is checked by the second path.

## 8. Independent second path (headline joint fit)

A different statistic and route: per-cell mean of ln(vtilde) (vtilde < VTCAP) against R = 16 skies drawn DIRECTLY from an
alpha = 1.39 pool (no importance weights), errors by jackknife over pairs; the same terms; it reports the best single term,
rho0 and rho of the headline model. Agreement: the same best single term and rho0 within 2 sigma (in ln units / 1).

## 9. Tables

Excess (data vs baseline Newton, and data vs best model) in quantile bins of: distance, separation, angular separation,
fainter-star G, primary bp_rp, RUWE_max, total mass, own velocity error sigma_v / v_c; per sample.

## 10. Compute and hygiene

`caffeinate -i nice -n 17 python3 -I -B`, at most 4 processes, < 8 GB, part files on disk under a git-ignored scratch folder
(`real_research/data/widebinaries/dr4_extract_bulk/of1/`), compact JSON / text outputs in this folder. No home paths, no
names. Later changes go in an append-only `DEPARTURES.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
