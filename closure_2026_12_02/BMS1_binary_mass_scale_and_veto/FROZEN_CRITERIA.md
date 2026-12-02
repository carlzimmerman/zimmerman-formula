# BMS1 frozen criteria: binary mass scale (Part A) and companion veto (Part B)

Written 2026-12-02 (Gaia DR4 release day) BEFORE any BMS1 DR4 query was sent and before any DR4 wide-binary catalogue,
fit line or gamma-hat was read. Committed alone. Information only: nothing here changes, gates or replaces any
registered DR4 result. kappa = 1/2 and 5.41 are FITTED. Footings (canonical a0 9.36e-11, alt 1.13e-10) are never
pooled. Rule 6 stays ADOPTED. Adopts nothing.

The session "Gaia DR4 release time" owns the release-day wide-binary chain. BMS1 never runs its wrapper, its G-steps
or `catalog_builder`, and never reads the G8 catalogue, any `pipeline_dr4.log` or any DR4 fit line before that session
has committed the registered DR4 fit lines.

## 0. What the registered chain does with mass (read from code, pinned)

- Pipeline `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py`, sha256 `7c884e0e...3007c9` (the O9 fit).
- Per-star mass: Banik et al. 2024 (MNRAS 527, 4573) eq. 6 cubic, M_G = 4.887 - 5.693 x + 0.4164 x^2 + 0.9611 x^3,
  x = ln(M/Msun), inverted by `mass_of_MG` with M_G clipped to [0.6, 11.1]. No colour or metallicity term; no
  extinction correction (catalogue cut A_V < 0.5 instead).
- `catalog_builder/build_catalog.py` `frozen_cuts`: M_G,i = G_i - 5 log10(d/10), d the mean of the two parallax
  distances; M1, M2 written to the catalogue; mass-range cut 0.464 < M_tot < 4.31.
- `ingest_csv`: g_N = G M_tot / s^2, v-tilde = v_perp / sqrt(G M_tot / s). So v-tilde ~ M_tot^(-1/2) and
  log10 y = log10(g_N / a0) moves by log10 of the mass factor.
- `fit_gamma`: per-bin medians of v-tilde in 8 bins of log10 y; a normalisation nuisance kappa anchored on the
  bins with log10 y >= 0.5 and profiled over the deep bins; gamma on a grid of step 0.0025 (0.90 to 1.50).
  Consequence named in advance: a mass factor that is the same for every star is largely absorbed by the anchored
  kappa; what survives is (i) the shift of each pair across the y bins and (ii) any dependence of the factor on M_G,
  which differs between the anchor (high-y, close or massive pairs) and the deep bins.
- The Amendment A2 script `closure_2026_11_25/SB1_self_built_dr4_curve/sb1_curve_a2.py` is the Milky Way curve
  builder and assigns no wide-binary mass; it is named here only because the task listed it.

## Part A: the mass scale

### A1. Data (DR4, one async TAP query, anonymous, never from the DR4 wide-binary catalogue)

```
SELECT m.solution_id, m.source_id, m.m1, m.m1_lower, m.m1_upper, m.m2, m.m2_lower, m.m2_upper,
       m.fluxratio, m.fluxratio_lower, m.fluxratio_upper, m.combination_method, m.m1_ref, m.flag,
       g.parallax, g.parallax_error, g.phot_g_mean_mag, g.bp_rp, g.b,
       o.parallax AS nss_parallax, o.parallax_error AS nss_parallax_error
FROM gaiadr4.nss_masses AS m
JOIN gaiadr4.gaia_source AS g ON g.source_id = m.source_id
LEFT JOIN gaiadr4.nss_two_body_orbit AS o ON o.solution_id = m.solution_id
WHERE g.parallax > 4 AND g.phot_g_mean_mag < 17 AND ABS(g.b) > 15 AND m.m2 IS NOT NULL
```
One query at a time; on HTTP 429 back off >= 10 minutes; never while a release-chain fetch is in flight if avoidable.
The DR3 rehearsal uses the same query on `gaiadr3.binary_masses` / `gaiadr3.gaia_source` / `gaiadr3.nss_two_body_orbit`.
The DR4 Babusiaux et al. mass-luminosity paper: its table was not found public at freeze time (search 2026-12-02);
if it is public when Part A runs, its relation is compared as a third column (information), never substituted.

### A2. Matching rules (the sample)

1. Dynamical rows only: `combination_method` contains `SB2` (case-insensitive) AND does not contain the token `M1`
   (an imported primary mass), AND `m1_ref` is null/empty or names no isochrone/FLAME/MLR/photometric source
   (case-insensitive keywords: isochron, flame, mlr, lumin, photom, apsis, padova, parsec, basti). The distinct
   (combination_method, m1_ref) pairs and their counts are printed before the rule is applied; the rule is not changed
   after seeing them.
2. Distance: parallax = `nss_parallax` when finite, else `gaia_source` parallax; parallax/error >= 40 (the chain's cut);
   parallax > 4 mas; |b| > 15; system G < 17.
3. Masses: m1, m2 finite and > 0; sigma_ln m = 0.5 ln(m_upper/m_lower) <= 0.3 for both.
4. Main sequence and colour window of the sample: system bp_rp in [0.4, 3.6]; per-component M_G in [0.6, 11.1] (the
   chain's MLR validity; the DR3 proxy catalogue's per-star M_G runs 1.06 (1st pct) to 11.1).

### A3. Mass-scale ratio r(M_G)

r = M_dyn / M_chain, where M_chain is what the chain would assign to a star of that luminosity.
- PRIMARY (per component): when fluxratio f is finite and 0 < f <= 1.5:
  G_1 = G_sys + 2.5 log10(1 + f), G_2 = G_1 - 2.5 log10 f; M_G,i = G_i + 5 log10(parallax_mas/100);
  M_chain,i = `mass_of_MG(M_G,i)` (the frozen pipeline's own function, imported unchanged); ln r_i = ln(m_i / M_chain,i).
  Both components are points; a system is the resampling unit.
- SECONDARY (system light, no flux ratio): the scalar r solving
  -2.5 log10(10^(-0.4 MG(m1/r)) + 10^(-0.4 MG(m2/r))) = G_sys + 5 log10(parallax_mas/100), MG = the pipeline's
  `MG_of_mass`, by bisection on ln r in [-2, 2]; binned at M_G of the primary, MG(m1/r).
- Bins of M_G: edges [0.6, 3, 4, 5, 6, 7, 8, 9, 10, 11.1]. A bin with < 10 points is NOT EVALUABLE with its N.

### A4. Error model

Per point sigma_i^2 = sigma_ln m^2 + (sigma_MG / F')^2, F' = dMG/dlnM of the cubic at the point, sigma_MG from the
flux-ratio interval and the parallax error. Per bin: maximum-likelihood mean mu of ln r with an intrinsic scatter s
(MLR scatter: metallicity, age), weights 1/(sigma_i^2 + s^2). Error on mu: bootstrap over systems, 1,000 draws, seed
20261202. Also printed: the bin median and the unweighted scatter. Sample-weighted offset
<ln r> = sum_b w_b mu_b over evaluable bins, w_b = the DR3 proxy catalogue's per-star share in bin b
(proxy counts per bin, frozen: 179, 406, 955, 1239, 1417, 1392, 1382, 1696, 1875, 1796), renormalised over evaluable bins.

### A5. Propagation to gamma-hat (per footing, never pooled)

- Proxy catalogue: `real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv` (6,210 pairs; sha256 6fff64d9...).
  The DR4 G8 catalogue is NOT used for Part A (the DR3 build stands in for the sample's M_G mix). After the release
  session commits its fit lines, the same propagation MAY be repeated on G8 as a labelled addendum (information).
- Perturbed catalogue: each star's M_G = `MG_of_mass(M_i)`; ln r(M_G) linear in M_G between bin centres, constant
  beyond the outer evaluable centres; M_i' = M_i * r(M_G,i) (the chain over-assigns mass if r < 1, so the true
  mass is M_chain * r). v_perp, s, d unchanged; no re-cut on the mass range (the catalogue is fixed; the fit alone).
- Fit: one child process loads the pipeline by path (sha256 checked), runs its `main()` on the proxy CSV exactly as
  O9 does, records for each footing the model object and the RNG state passed to `run_fit`, then for the baseline
  and each perturbed catalogue restores that RNG state and calls the pipeline's own `run_fit` with the same model.
  Check K1: the baseline refit reproduces `main()`'s gamma-hat and sigma_fit exactly on both footings.
- Delta gamma = gamma-hat(perturbed) - gamma-hat(baseline), reported two ways: (i) the registered grid value
  (step 0.0025); (ii) a sub-grid value from a parabola through the profile chi2 at the grid minimum and its two
  neighbours (chi2 recomputed by a copy of `fit_gamma`'s lines; check K2: its argmin equals `fit_gamma`'s).
- Error on Delta gamma: 20 Monte Carlo draws of the bin means mu_b from N(mu_b, sigma_mu_b) (bins independent),
  seed 20261202; sigma_Delta = std of the sub-grid Delta over draws. Point value = the central r(M_G).
- Output per footing: Delta gamma (grid and sub-grid) +- sigma_Delta, offered as a CANDIDATE sigma_sys term
  |Delta gamma| (+ sigma_Delta). Feeding it into the registered sigma_sys or fit needs an owner decision; BMS1 does not.
- Also printed: Delta gamma for a flat r = exp(<ln r>) (to show how much the anchored kappa absorbs), and for flat
  r = 0.95 and 1.05 (sensitivity).
- Words: none for any theory. A Delta gamma below one grid step is written "below the fit's grid resolution (0.0025)".

### A6. Twin A (planted mass bias, must be recovered)

On the DR3 rehearsal dynamical sample (or, if it has < 50 systems, on a synthetic sample with the DR3 masses' mix):
replace each component's magnitude by MG(m_i / r_plant) with r_plant(M_G) = 0.90 + 0.02 (M_G - 6) plus Gaussian
noise 0.05 mag, recompute G_sys and f, run A3-A4 unchanged. PASS if every evaluable bin's mu is within 2 sigma of
ln r_plant at the bin's mean M_G. Mutant (BMS1_MUTATE=1, sign of ln r flipped in A3) must FAIL. A twin that does not
bite makes Part A NOT READY. The propagation path is also exercised on a planted flat r = 0.90: |Delta gamma| must
exceed zero on the sub-grid value (the path moves the fit).

### A7. DR3 rehearsal (non-scoring)

A1-A5 run on DR3 (`gaiadr3.binary_masses`) as a code-path test. DR3 numbers are printed watermarked
"DR3 REHEARSAL, NON-SCORING" and are never results.

## Part B: the companion veto

### B0. Moot check (done before freezing)

`nss_multiplicity` is NOT among the 16 tables cut 12 counts. Manifest `manifest_dr4.json` `cut12_nss.counted_tables`:
bh_two_body_orbit, nss_acceleration_astro(_supp), nss_multiple_orbits(_supp), nss_non_linear_spectro,
nss_resolved_pair(_supp), nss_two_body_orbit(_supp), nss_vim_fl, resolved_pair_orbit, rv_combined_orbital_solutions,
rv_constrained_multiple_systems, rv_constrained_single_systems, rvs_two_body_orbit. It is listed under
`cut12_nss.diagnostic.uncounted_tables` with nss_masses (TASKS.md row 29; DR4G1A B1). So Part B is NOT moot.

Expectation stated in advance: DR4's `nss_multiplicity` lists every resolved pair (within 4 arcsec) a source is in,
and `nss_resolved_pair` is counted, so the veto may remove few or no pairs beyond cut 12. If it removes 0 pairs the
variant IS the registered catalogue and the row reads "veto contained in cut 12: 0 pairs removed" with no fit.

### B1. Rule

Variant catalogue = the registered G8 primary catalogue (`wide_binaries_dr4.csv`, as committed by the release
session) minus every pair where EITHER star has any row in `gaiadr4.nss_multiplicity` (number_of_pairs >= 1).
A wide pair's own partner cannot be a `related_sources` entry (s > 2 kAU at d < 250 pc is > 8 arcsec; the table's
radius is 4 arcsec), so any entry shows a third body.
Source of the flags: the release chain's G5 `nss_multiplicity` id file if it covers every G8 component id (read only
after the trigger); otherwise one narrow upload query of the G8 component ids to `gaiadr4.nss_multiplicity`
(source_id, number_of_pairs), under the A1 rate rules.

### B2. Fit and words (per footing, never pooled)

The frozen pipeline (sha256 7c884e0e...) is run unchanged on the variant CSV through VET1's child-fit path
(`closure_2026_12_01/VET1_dr4_information_vetoes/vet1_rows.py`, sha256 3bea8581..., imported, not edited; its
heavy-job / release-window gate applies). Reference = the registered fit lines as committed by the release session
(no refit of the primary by BMS1). shift = (gamma-hat_veto - gamma-hat_reg) / sigma_fit_reg. Words (VET1's):
shift <= -2 "Consistent with contamination"; shift >= +2 "Veto raises gamma-hat"; else "No contamination signal from
this veto". Variant with < 1,000 pairs: NOT EVALUABLE with N.
Direction named in advance: "contamination can only raise the ratio", so removing contaminated pairs can only lower
gamma-hat or leave it; a shift <= 0 is the CONSISTENT direction; a shift >= +2 is the inconsistent direction and is
reported as a flag on the veto or the sample, never as a result about any theory. The variant never changes the
registered result.

### B3. Trigger

Part B runs ONLY after the "Gaia DR4 release time" session has committed the registered DR4 fit lines
(`pipeline_dr4.log` / its [7(e)] lines in the release folder, in a commit on origin/main). Until then BMS1 does not
read the G8 catalogue, the G5 id files or any fit.

### B4. Twin B (planted triple contamination, must be caught) and DR3 rehearsal

On the DR3 proxy catalogue: choose 10 % of pairs (seed 20261202), multiply their v_perp by 1.5, and give one star of
each a synthetic `nss_multiplicity` row. Contaminated fit vs veto fit on both footings. PASS if (a) the contaminated
gamma-hat exceeds the clean one, (b) the veto catalogue equals (clean minus the planted pairs) byte for byte, and
(c) the veto shift against the contaminated reference reads "Consistent with contamination" OR is <= 0 with the
contaminated-minus-clean shift >= 2 sigma_fit. Mutant (BMS1_MUTATE=2: remove a pair only if BOTH stars have rows)
must FAIL (keeps every planted pair). Code path on DR3's own data: DR3 has no `nss_multiplicity`; the path is run
with DR3 `nss_two_body_orbit` membership as the stand-in flag (non-scoring).

## Done means

Criteria committed first; Part A numbers per footing (DR4, plus DR3 rehearsal); Part B frozen and waiting with its
trigger, or run after the registered fit lines exist; RESULT.md; commit and push with explicit paths.
