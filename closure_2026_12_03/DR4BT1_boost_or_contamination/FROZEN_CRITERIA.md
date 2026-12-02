# DR4BT1 frozen criteria: does the DR4 wide-binary excess follow acceleration or astrometric quality?

Committed ALONE, before any number in this lane is computed from the DR4 catalogue. POST HOC, INFORMATION ONLY.
Statistical errors only. Changes no registered label (UNDECIDED stays on both footings). Footings never pooled. kappa = 1/2
FITTED. Rule 6 stays ADOPTED. Adopts nothing. No sentence in this lane may say the data confirm, support or rule out a theory;
the lane reports measurements and distances.

Question (owner's words, relayed): "we need to know if there is a boost or not". The two readings are tested against each
other with equal machinery: (i) the excess is keyed to the pair's internal acceleration (a law of gravity, including the bare
law "Arm A"); (ii) the excess is keyed to astrometric quality (unseen close companions). Both are controlled at once.

## Inputs (read-only)

- Catalogue: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` (7,416 pairs).
- Per-star columns: `real_research/data/widebinaries/dr4_extract/stage_A.npz` and `stage_G_corr_primary.npz`, loaded with
  DR4HC1's `load_pairs` (imported unchanged).
- Machinery imported unchanged: DR4NZ1 `nz1_run.py` (orbit pool, `draw_orbits`, `chol`, `gfit` = the frozen pipeline's gamma
  fit on NZ1's rebuilt model, cached `nz1_models.npz`), DR4HC1 `hc1_run.py` (`load_pairs`, `orbit_pool_vz`, `mock_obs`,
  `rb_fast`), DP8's `sepbins_data` (registered r_b), ARA5 `ara5.py` (the part above its K0 block is executed unchanged in a
  namespace: `cat_geometry`, `vboost("M1_ArmA", ...)`, `B_M1`, the QUMOND solver with the registered kernel and the Galactic
  external field).
- Ladder catalogues for B6: the registered catalogue filtered to `R_chance < 0.001` (rung V1, 6,599 pairs, as
  `dp3_sigma_sys.py` builds it) and `nss_off_rung_dr4.csv` (rung V3, 7,909 pairs).

## Definitions

- Acceleration: the pipeline's own variable, `gN = G (M1 + M2) MSUN / s^2` exactly as `wbp.ingest_csv` computes it (s =
  catalogue `sep_kAU`, masses = catalogue photometric masses), in units of a0 per footing (canonical 9.36e-11, alt 1.13e-10).
  Tercile membership in gN does not depend on the footing (a0 is a constant factor), so the MEASURED cells and slopes are the
  same on both footings; the bare law's prediction and the gamma fits are per footing.
- R = max(ruwe1, ruwe2) (HC1's RUWE_max). Tercile edges: `np.quantile(R, [1/3, 2/3])` over the 7,416 pairs (must equal HC1's
  1.0127, 1.0386).
- Indices: acceleration index a = 0 for the HIGHEST gN tercile, 1, 2 for the LOWEST gN tercile (so a law keyed to low
  acceleration predicts a POSITIVE acceleration slope). RUWE index q = 0 lowest R tercile, 1, 2 highest (companions predict a
  POSITIVE RUWE slope).
- Cell statistic (r_b): DP8's registered `sepbins_data` (median vtilde ratio to DP8's Newtonian model population, bootstrap
  error, boot 100, seed 5) on the cell's pairs, in the seven registered separation bins. A bin with fewer than 20 cell pairs is
  dropped for that cell (when all seven bins have >= 20 pairs, `sepbins_data` is called once with the registered edges, so the
  full sample reproduces the registered call exactly; otherwise it is called per kept bin). Cell value = inverse-variance
  weighted mean over the kept bins, weights 1/sig_b^2 from the data's bootstrap errors.
- Newton + noise prediction (NZ1 / HC1 machinery): R = 64 mock skies on the catalogue's own pairs (NZ1's seeds SEED0 + r,
  HC1's `mock_obs` with each star's 3x3 covariance), r_b per bin by `rb_fast`, cell value = the same weighted mean with the
  DATA's weights; prediction = mean over realisations, MC error = SD / sqrt(R).
- Delta (cell) = measured - Newton + noise; its error = hypot(data error, MC error).
- Bare law's prediction (ARA5's machinery, primary): ARA5's catalogue-pair route, `vboost("M1_ArmA", foot, ...)` on 40 orbits
  per pair (ARA5's seeds), r_b per bin = median(boosted) / median(Newton) - 1 over the cell's pair-orbits (vtilde < VTCAP), same
  bins kept, same data weights. This is the bare law's predicted excess over Newton (noiseless), per footing.
- Bare law + noise (secondary, needed for gamma and twin T1): the Newton + noise mock with each pair's orbital velocity
  multiplied by sqrt(B_M1(foot, r3d, Mt, mu, avg=True)) (ARA5's mu-averaged form, the form ARA5 uses on the pipeline route),
  r3d from the drawn orbit (r3d = (s/u) sqrt(u^2 + z^2)). R = 16 per footing. Its cell r_b is printed beside the primary.
- Weighted linear fit (B1): over the 9 cells, Delta_c = c0 + b_A a + b_Q q, weights 1/err_c^2, errors from (X^T W X)^-1
  (not rescaled; chi2 printed). z_A = b_A / sig_A, z_Q = b_Q / sig_Q. The bare law's predicted slopes: the same fit with the same
  weights on the bare law's predicted cell values; its distance d_A = (b_A,law - b_A) / sig_A.
- Companion template (equal treatment of the other reading): Newton + noise mock plus an isotropic added velocity of 0.15 km/s per
  axis on every top-RUWE-third pair (R = 16); its predicted slopes are printed beside the bare law's.

## Tests

- B1: 3 x 3 table (N, measured weighted r_b +- err, Newton + noise, Delta, bare law per footing, bare law + noise per footing,
  companion template). Slopes b_A, b_Q with errors; bare-law slopes per footing; companion-template slopes.
- B2: cleanest = q = 0. Stricter = q = 0 AND HC1's H1 "not over-luminous" (eligible and no component >= 0.35 mag above HC1's
  ridge; HC1's code path, recomputed identically). For each: N; gamma per footing with sigma_fit (`nz.gfit`, rng seed 1, the
  frozen fit on NZ1's rebuilt model); Newton + noise gamma (mean of R = 64 mocks, same subset); bare law + noise gamma (R = 16);
  the seven r_b bins and weighted mean; r_b in the three acceleration terciles (the B1 row); bare law's predicted r_b for exactly
  these pairs. Distances: r_b pull = Delta / err; gamma from Newton = (g - g_N) / hypot(sig_fit, MC); gamma from the bare law =
  (g - g_law) / hypot(sig_fit, MC); gamma from the pooled registered value (1.1375 +- 0.0475 canonical, 1.1575 +- 0.0487 alt):
  (g - g_reg) / sqrt(sig_fit^2 - sig_reg^2) (nested-subsample error; printed also with sig_fit alone); r_b from the bare law =
  (meas - (NN + law)) / err where NN + law = Newton + noise prediction + bare-law excess.
- B3: the same for q = 2.
- B4: permutation nulls, 500 each. Null Q (RUWE at fixed acceleration): within each acceleration tercile, permute R among the
  pairs (numpy default_rng(1001)); null A (acceleration at fixed RUWE): within each RUWE tercile, permute gN among the pairs
  (default_rng(2002)). Tercile edges fixed. Each permutation recomputes the 9 cells (data r_b with DP8's bootstrap; Newton +
  noise from the first 16 mock realisations) and the fit. Rank: one-sided p = (1 + #{null slope >= measured}) / 501, for b_Q under
  null Q and b_A under null A; the measured slopes in B4 use the same 16-realisation prediction.
- B5: Spearman rank correlation of R with total mass, fainter-star G (max of the two), redder colour (max bp_rp), distance,
  separation and gN. Matched comparison: cells = quartiles of log s x quartiles of log Mt (16 cells; this also fixes gN within a
  cell to the spread the quartiles allow); in each cell draw min(n_t1, n_t3) pairs from each of the bottom and top RUWE thirds
  without replacement (seeds 7 to 16). DD = Delta(top) - Delta(bottom) (weighted r_b, Newton + noise from the 64 mocks), with
  error hypot of both; median log gN, s and Mt of each matched set printed.
- B6: ladder facts, computed. Measured shifts (from `sigma_sys_dr4.json`, base fit 1.1400 / 1.1525): V1 (R_chance < 0.001)
  +0.0825 canonical / +0.0600 alt; V3 (NSS-off rung) seed mean Delta_bar +0.0018 / +0.0053 (single seed -0.0325 / -0.0300,
  information). Predictions, R = 32 mock skies each, gamma by `nz.gfit` on V0, V1 (V1 subset of the same V0 mock) and V3 (its own
  mock on its own pairs and stars): companion reading = Newton + noise + HC1's best H8 setting (0.10 km/s per axis on a random 50 %
  of pairs); boost reading = bare law + noise (mu-averaged Arm A, per footing). Predicted shift = mean of gamma(Vk) - gamma(V0)
  over realisations, with its realisation SD. A reading "reproduces" a fact when the measured shift lies within 2 realisation
  SD of its predicted mean. Say which reading, if either, reproduces both.

## Words (one per footing; on the B1 slopes and B2's cleanest third)

- `EXCESS FOLLOWS ACCELERATION`: z_A >= +2, |z_Q| < 2, and the cleanest third's r_b pull (Delta / err, weighted mean) >= +2.
- `EXCESS FOLLOWS ASTROMETRIC QUALITY`: z_Q >= +3, z_A < +2, d_A = (b_A,law - b_A) / sig_A >= +2 on that footing, and the
  cleanest third's |r_b pull| < 2.
- `BOTH`: z_A >= +2 and z_Q >= +2.
- `NO POWER` otherwise, with the numbers.
Order of evaluation: ACCELERATION, ASTROMETRIC QUALITY, BOTH, NO POWER. If check K1, K2 or K3 fails, or twin T1 or T2m fails,
the word is printed as "NO WORD (check / twin failed)" with the numbers.

## Checks

- K1: full-sample r_b bins reproduce the registered +0.0310 +0.0291 +0.0810 +0.0627 +0.0726 +0.0494 +0.1035 to 4 decimals.
- K2: this lane's sub-sample estimator with the all-true mask returns the full-sample ratios and errors exactly; and the bare-law
  catalogue route on the full sample returns ARA5's M1_ArmA r_b (ara5.json) to 1e-9.
- K3: the cleanest third's weighted mean r_b and error equal HC1's h2_t1 values (`hc1_results.json`) to 4 decimals, and its
  Delta is within 0.002 of HC1's +0.010.
- K4 (identity): this lane's boosted mock with boost = 1 equals HC1's `mock_obs` bit for bit.

## Twins

- T1: replace the data by ONE bare law + noise mock (canonical, realisation seed SEED0 + 9001) on the real pairs, cells from the
  real R and gN; run B1. Pass: z_A >= +2 and |z_Q| < 2.
- T2m: one Newton + noise mock (seed SEED0 + 9002) with the orbital velocity multiplied by 1.10 on every top-RUWE-third pair (a
  pure quality-keyed boost with no acceleration dependence by construction). Pass: z_Q >= +3 and |z_A| < 2.
- T2 (as briefed): one Newton + noise mock (seed SEED0 + 9003) with 0.15 km/s per axis added on every top-RUWE-third pair. Pass
  line as briefed: z_Q >= +2 and |z_A| < 2. Departure from the brief, stated before computing: an added velocity of fixed size
  raises r_b more at low v_circ, i.e. at low acceleration, so this twin can legitimately produce an acceleration slope; its
  outcome is reported as information on how a companion velocity projects onto b_A, and it does not gate the word (T1 and T2m do).

## What the test cannot decide (stated in advance)

A law that depends on stellar mass, luminosity or colour rather than on acceleration; companions that leave no mark on RUWE
(wide or faint companions, long periods); RUWE responding to colour / magnitude calibration rather than to companions; a law and
contamination acting together with amplitudes the 9 cells cannot separate. Gamma fits on thirds are noisy (sigma_fit about
0.08) and can sit near grid edges.

## Limits

Total memory under 16 GB; at most 3 worker processes at `nice -n 10`. Stop after about 80 minutes and write what exists, keeping
B1, B2, B4 and the twins. Scratch: `real_research/data/widebinaries/dr4_extract_bulk/bt1/` (git-ignored). No network.
