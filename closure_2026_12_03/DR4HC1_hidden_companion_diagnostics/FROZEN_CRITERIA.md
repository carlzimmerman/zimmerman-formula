# DR4HC1 frozen criteria: does the DR4 wide-binary excess behave like contamination by unseen close companions?

POST HOC, INFORMATION ONLY. Statistical errors only. Changes no registered label. Written and committed ALONE, before any number
is computed from the DR4 catalogue in this lane (only the catalogue's column header and the extract's field list were looked at).
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. No sentence of this lane may say the data confirm, support or rule out
a theory of gravity.

## Question

DR4NZ1 (closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md) found the excess of the registered binned statistic r_b over
Newton + Gaia noise concentrated in the low-mass half and rising with eta (noise in units of v_circ), and not reproduced by the
stated proper-motion errors. An added velocity that does not scale with v_circ would give that pattern. This lane asks whether the
excess also follows the columns that flag unseen close companions.

## Inputs (read-only)

- Catalogue: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` (7,416 pairs).
- NSS-off rung: same folder, `nss_off_rung_dr4.csv`; the H4 group = its pairs whose (source_id1, source_id2) is not in the catalogue.
- Per star: `real_research/data/widebinaries/dr4_extract/stage_A.npz`; parallax-PM correlations from `stage_G_corr_primary.npz`
  (set to 0 for any star missing there; the count is reported).
- Machinery imported unchanged from `closure_2026_12_03/DR4NZ1_noise_inflation/nz1_run.py`: DP8's registered r_b
  (`dp8.sepbins_data` against DP8's model population), the frozen pipeline's gamma fit (`gfit`: `wbp.bin_medians` + `wbp.fit_gamma`
  against the pipeline model as `main()` builds it, read from NZ1's cached `nz1_models.npz`), and the Newton + noise mock
  (`orbit_pool`, `draw_orbits`, `mock_observables`, variant f1.0: each star's own 3x3 Gaia covariance, builder's observable
  conventions). This lane's mock adds one optional term (H8, T2): a velocity added to the relative sky velocity before noise.

## Statistics, per sub-sample

- N; r_b in the seven registered bins with DP8's bootstrap error; weighted mean r_b (weights 1/sigma_b^2) with error
  1/sqrt(sum w).
- Prediction: the same statistics on R = 64 Newton + noise mock skies (seeds as NZ1: 20261203 + r), restricted to the same pairs.
  Monte Carlo error = SD / sqrt(R).
- Measured minus predicted: Delta = wm_meas - wm_pred, error sigma = sqrt(err^2 + mc^2).
- Group difference for a split (A = the group companions predict to carry more excess, B = the other):
  DD = Delta_A - Delta_B, sigma_DD = sqrt(sigma_A^2 + sigma_B^2) (disjoint pairs). Reported as DD / sigma_DD.
- gamma_inf per footing (canonical, alt; never pooled) through `gfit` on the data and its mean over the R mocks. Information only.

## Splits (exact definitions)

- H1 over-luminosity. M_G = G + 5 log10(parallax / 100 mas) for each component (own parallax; no extinction, d < 250 pc). Ridge:
  median M_G of all catalogue stars (both components, those with finite bp_rp and parallax > 0) in bp_rp bins of width 0.1 mag
  from -0.5 to 5.0; bins with at least 20 stars; linear interpolation between bin centres. A star is over-luminous if
  M_G < ridge - 0.35. A = pairs with at least one flagged component, B = none flagged. Pairs with a component lacking bp_rp or
  outside the ridge's colour range are excluded from H1 and counted.
- H2 RUWE. ruwe_max = max of the two. Pairs with a NULL RUWE on either component form the NULL group (reported, count stated).
  Others in terciles of ruwe_max (catalogue quantiles). A = top tercile, B = bottom tercile (middle reported).
- H3 ipd_frac_multi_peak. B = both components 0; A = at least one component >= 1. NULL on either component: separate group.
- H4 positive control. A = the NSS-off rung pairs not in the catalogue (expected 493), B = the registered catalogue. Their own
  Newton + noise mocks (same machinery; correlations 0 where missing). Estimators respond if DD / sigma_DD >= 2.
- H5 distance. A = d_pc above the catalogue median, B = at or below.
- H6 radial velocities (pairs with both RVs finite). dRV = rv1 - rv2, e = sqrt(e1^2 + e2^2), z = dRV / e. Per mass half
  (total mass below / at or above 1.2535 Msun, NZ1's split): N, robust width 1.4826 MAD(z), fraction |z| > 3, median |dRV| / v_circ.
  Prediction: z_pred = (v_z orbit + e N(0,1)) / e with v_z the line-of-sight relative velocity from the same conditioned orbit draws
  (the pool rebuilt with its z velocity; vx identity with NZ1's pool checked), R = 64. Companion signal = low-half excess of
  fraction |z| > 3 over prediction larger than the high half's, in sigma (binomial errors). Caveat stated in advance: gravitational
  redshift and convective-shift differences between unlike components, and RVS zero-point trends with colour, are not modelled.
- H7 mass at fixed everything else. Cells = quartiles (catalogue quantiles) of log sep_kAU x d_pc x G of the fainter component
  (64 cells). In each cell the larger of {low-mass, high-mass} is randomly subsampled to the smaller one's count (rng seed 7):
  matched low and matched high samples with identical cell occupation. Report both, DD = low - high. Repeat for seeds 7..16 and
  report the spread of DD (seed 7 is the headline). H7b: the low-mass half split into both components bp_rp >= 1.8 (M dwarfs by
  colour) / not both.
- H8 added velocity. Mock f1.0 plus, on a random fraction f of pairs (drawn per realisation), a relative velocity drawn from an
  isotropic 3-D Gaussian of per-axis dispersion sigma_extra (only the two sky components enter), added before noise.
  Grid sigma_extra in {0.05, 0.10, 0.15, 0.20, 0.30} km/s x f in {0.2, 0.5, 1.0}; R = 32 per setting. A setting FITS if all three:
  (a) chi2 of the seven measured bins against its prediction (errors sqrt(sigma_b^2 + mc^2)) has p >= 0.05 (7 dof);
  (b) low-minus-high mass weighted-mean difference, measured minus predicted, within 2 sigma;
  (c) chi2 of the three eta-tercile weighted means (NZ1's eta definition) against prediction has p >= 0.05 (3 dof).
  The best setting by summed chi2 is reported in any case. Nothing is adopted.

## Word (one, r_b-based, footing-free because r_b uses no a0; gamma per footing is information)

- `CONTAMINATION-LIKE`: at least two of H1, H2, H3, H5 have DD / sigma_DD >= +2 AND at least one H8 setting FITS.
- `NOT CONTAMINATION-LIKE`: none of H1, H2, H3, H5 has DD / sigma_DD >= +1 AND H4 has DD / sigma_DD >= +2.
- `MIXED` otherwise, with the list of which tests point which way.

## Checks (before any word; a failed check gives NO WORD)

- K1: full-sample r_b reproduces the registered seven bins to four decimals.
- K2: every catalogue star found in stage_A exactly once (no missing, no duplicate source_id).
- K3: the sub-sample estimator with the all-true mask returns the full-sample r_b exactly and gamma equal to NZ1's rebuilt-model
  refit (1.1375 canonical / 1.1525 alt).

## Twins

- T1: the H1 flag shuffled among the H1-eligible pairs (seed 11): |DD| / sigma_DD < 2 required. Also 20 shuffles (seeds 11..30)
  reported: fraction beyond 2 sigma.
- T2: plant sigma_extra = 0.2 km/s (f = 1) on the H1-flagged pairs only, in the Newton + noise mocks; the mock group difference
  (flagged minus unflagged, planted minus unplanted, mean over R) must reach >= 2 data sigma_DD. PASS required.

## What these tests cannot do (stated in advance)

They cannot detect companions that leave no mark in photometry, RUWE, the image parameters, the multiple-star tables or the RVs.
A law of gravity that depended on stellar mass or luminosity would not be excluded by them. Footings are never pooled.

## Outputs

`hc1_run.py`, `hc1_results.json`, `hc1_results.out`, `RESULT.md` in this folder; scratch in
`real_research/data/widebinaries/dr4_extract_bulk/hc1/` (git-ignored).
