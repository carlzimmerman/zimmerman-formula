# ARA5: which separation-dependence do the Gaia DR4 wide binaries allow? FROZEN CRITERIA

Written 2026-12-03 and committed ALONE, before any ARA5 code exists and before any number is computed from the DR4 catalogue by this lane. (The seven registered r_b values and the two pipeline gamma-hat values below were already printed by the record, in `closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out` and `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out`; they are read, not recomputed, except as check K3.)

**Status words, fixed now.** POST HOC. Information only. Statistical errors only. Carries no registered weight in either direction. The registered systematic error for the DR4 wide-binary fit does not exist yet (`sigma_sys_dr4.json` is absent), so no word here is a verdict on any theory. No sentence in this lane may say the data confirm or support a theory. Contamination by unseen companions can only raise the velocity ratio, so a reading above Newton may be contamination. kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.

Read-only everywhere outside this folder; never edits `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` (imported read-only) or anything under `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/`. The pipeline's `proj-` / `[aniso]` lines are not used (a separate lane showed they mix two coordinate frames). Scratch files go in `real_research/data/widebinaries/dr4_extract_bulk/ara5/` (git-ignored). No network.

## Inputs

- Catalogue: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv` (7,416 pairs, 2 to 30 kAU).
- Measured r_b (Amendment 14(c), DP8's code), bins [2,3,5,7,10,15,20,30] kAU: +0.0310 +- 0.0164, +0.0291 +- 0.0155, +0.0810 +- 0.0254, +0.0627 +- 0.0280, +0.0726 +- 0.0401, +0.0494 +- 0.0643, +0.1035 +- 0.0839.
- Measured gamma-hat (frozen pipeline): canonical 1.1375 +- 0.0475, alt 1.1575 +- 0.0487 (sigma_fit).
- Footings: canonical a0 = 9.36e-11, alt a0 = 1.13e-10 m/s^2 (the pipeline's constants). Never pooled.
- Galactic field: the pre-registered observed value GEXT_PHYS = 1.778e-10 m/s^2 (the pipeline's constant, Amendment 10's input). Where a law needs the Newtonian external field it is the closure inversion of 1.778e-10 / a0 under the law's own nu (x = y nu(y)), as `aqual_efe_full_solve_2026.py` does (y_extN 1.289 canonical / 0.992 alt).

## Kernel

nu(y) = 1/(1 - exp(-sqrt(y))) (Amendment 8/10's registered kernel). mu(x) is its conjugate: mu(x) = y(x)/x with x = y nu(y), inverted on a log table.

## Models (no parameter fitted to DR4 except the listed scans)

- **M0 Newton.** Force boost B = 1.
- **M1 Arm A as registered, in the CW1 implementation.** CW1's axisymmetric multipole QUMOND solver (`cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py`, class `Solver`, form "PQ", copied verbatim apart from the kernel) for a point of total mass in a uniform Newtonian external field, with the registered kernel above and the Amendment 10 field 1.778e-10. CW1 solves QUMOND, not one-field AQUAL; Amendment 10's own file found AQUAL and QUMOND close but not identical; this lane uses QUMOND because it is CW1's route and the AQUAL Picard solve does not fit the time budget. Stated as a departure.
- **M2 isotropic external-field response.** B = nu( sqrt(y_int^2 + y_extN^2) ), y_int = G M_tot / (r^2 a0) (KT20's 1D form, `gam1d` in cw1.py, with the Newtonian external field). No direction dependence.
- **M3 distance-screened.** B = 1 + (B_M - 1) S(r), S(r) = 1/(1 + (r_s/r)^3), r the 3D separation; M3a with B_M from M1, M3b with B_M from M2. Scan r_s in {0.3, 0.5, 1, 2, 3, 5, 8} kAU. The best r_s per scan is the grid point of least chi2 (no offset column); its range is every grid point with Delta chi2 <= 1 (grid-limited, said so if it touches a grid end).
- **M4 modified inertia, simplest algebraic stand-ins (NOT a full theory; no orbit-averaging, no non-locality in time, no self-consistent orbits).** Each body i's acceleration a_i obeys
  - M4a: a_i mu(a_i/a0) = g_N,i (Galactic field ignored), i.e. a_i = g_N,i nu(g_N,i/a0);
  - M4b: a_i mu( sqrt(a_i^2 + g_gal^2)/a0 ) = g_N,i with g_gal = 1.778e-10 (the actual Galactic acceleration, added in quadrature), solved by bisection;
  with g_N,1 = G M2/r^2, g_N,2 = G M1/r^2, and B = (a_1 + a_2)/(G M_tot/r^2). Needs both masses (catalogue columns M1_msun, M2_msun; the pipeline mirror's per-star masses).
- **M5 the 16 July benchmarks as plain numbers.** MOND 1.33, framework-as-modified-gravity 1.137, framework-MI 1.09. gamma_inf is the number itself. For the r_b shape they are carried by the pipeline's own declared shape `gamma_of_y(y_true, gamma_inf, y_extN(a0))` (a velocity boost), applied as below.

In every law model the velocity boost is sqrt(B) at the epoch's true 3D separation ("velocity scaling at fixed orbit", the pipeline's declared shortcut).

## (i) Predicted r_b in the seven registered bins (convention: CW1's DR3 "Q" route, on the DR4 catalogue's own pairs)

For every catalogue pair (its s_proj = sep_kAU, M_tot = M1 + M2, l_gal, b_gal) draw K = 40 orbits with CW1's `orbits3` (KT21's orbit draw: eccentricity e = U^(1/(alpha+1)), alpha = 1.2, uniform mean anomaly, isotropic orientation; seeds 2026110302 for orbits and 2026110402 for the sky rotation, as CW1). This gives the Newtonian vtilde vN, the 3D separation r = s_proj * (r/s_proj), and mu = cos(angle between the separation and the Galactic-centre direction) exactly as CW1 computes it. For M1/M3a the boost is CW1's tabulated gamma(x, mu) (bilinear `interp2`), x = r / sqrt(G M_tot/a0). Predicted r_b per bin = median(vN sqrt(B)) / median(vN) - 1 over the pair-orbits in the bin with vtilde < VTCAP = 6 on each side (the registered estimator's cap), where bin membership is by the catalogue s_proj. Gaia noise is not added (the catalogue carries no magnitudes); stated as a limitation. MC error of each predicted bin: SD over 20 bootstrap resamples of catalogue pairs (seed 7), reported, and added in quadrature to the registered bin error in chi2 (it is expected to be much smaller).

Cross-check (information, not used in the table): the same r_b computed with the frozen pipeline's own population (`make_population(1.5e6, default_rng(20261216), dr4=True)`, DP8's model population, mirrored with per-star masses and 3D separation; boost by g_true; M1 uses CW1's mu-averaged `gamma_avg`), r_b = median(boosted vtilde)/median(Newtonian vtilde) - 1 with DP8's masks.

## (ii) gamma_inf the frozen pipeline would report (CW1's route)

As cw1.py section "DR4 pipeline injection": master population `make_population(1,000,000, default_rng(20261216), dr4=True)`, `model_medians` per footing, data draws of N = 30,000 from `make_population(81,000)` (`draw()`), velocity boost applied to the true relative proper motion before noise, fit with `wbp.run_fit`. This lane uses a mirror of `make_population` that also returns M1, M2, M_tot and r3d; check K0 requires the mirror's returned pipeline keys to be bit-identical to `wbp.make_population` at the same seed. NREAL = 4 realisations per model, the SAME four draws for every model (common random numbers); gamma_inf = their mean, spread = their SD. M1 and M3a use CW1's mu-averaged `gamma_avg(x)` (CW1's convention). If this step is too slow for every scan point it is run for the best r_s and the two grid ends, and that is said.

## Comparison and words

- chi2_0 = sum over the 7 bins of (r_meas - r_pred)^2 / (sigma_reg^2 + sigma_MC^2), no offset, 7 degrees of freedom; p_0 = chi2 survival probability.
- chi2_c: one free multiplicative contamination factor c >= 1 on the ratio, 1 + r_meas = c (1 + r_pred), c fitted by least squares and clipped at 1; 6 degrees of freedom (7 when c sits at the bound 1 is NOT used; always 6). p_c reported.
- d_gamma = (gamma-hat - gamma_inf,pred) / sigma_fit, sigma_fit = 0.0475 canonical / 0.0487 alt.
- Per model per footing:
  - **ALLOWED**: p > 0.05 and |d_gamma| < 2;
  - **DISFAVOURED**: p < 0.003 or |d_gamma| > 3;
  - **MARGINAL**: otherwise.
  The primary word uses p_0 (no offset); a second word uses p_c (contamination allowed). Both printed. These words are post hoc, use statistical errors only, carry no registered weight, and are not theory verdicts.
- M5's r_b shape uses the pipeline's declared shape, so its chi2 is a statement about that shape at that amplitude, not about a law.

## Checks and twins

- **K0** mirror of make_population bit-identical to the pipeline's on the returned keys (same seed, N = 200,000).
- **K1** Newton through this chain: predicted r_b = 0 in every bin to within 3 x its MC error (exactly 0 by construction on the catalogue route; the pipeline-population cross-check must be within its MC error), and gamma_inf near the pipeline's own Newton value (the record quotes 0.9919 / 0.9794 through the pipeline in FN6 and 1.002 / 1.010 in CW1); line: |gamma_inf,N - 1| < 0.03.
- **K2** CW1's PQ reproduced: with CW1's own configuration (CW1's nu = 1/2 + sqrt(1/4 + 1/y), observed field 1.9e-10) this chain must give (a) CW1's DR3 Q_pred for PQ (+0.0514 canonical / +0.0542 alt) on the DR3 catalogue `real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv` to 1e-3, which tests the catalogue-pair route, and (b) gamma_inf within 2 x CW1's spread of 1.149 +- 0.027 canonical / 1.208 +- 0.007 alt (or within 0.02, whichever is larger), which tests the pipeline route. CW1's gamma_inf route never reads a catalogue (it draws the pipeline's population), so "DR3 geometry" applies to (a) only; said in the result. If either fails, the difference is explained, not hidden.
- **K3** DP8's code on the real DR4 catalogue reproduces the seven printed r_b values and errors exactly (to the printed 4 decimals).
- **T1** swap the measured values of bins 1 and 7: chi2_0 of M1 (canonical) must change.
- **T2** inject a known constant velocity boost 1.05 into a Newtonian mock (7,416 pairs drawn from DP8's model population, seed 31) and recover it with the registered estimator: the error-weighted mean r_b over the seven bins must be within 2 sigma of 0.05; and through the pipeline, the declared-shape injection at 1.1614 must be recovered within max(2 sigma_fit, 0.02) (CW1's K6).
- A mutant run (`ARA5_MUTATE=1`: nu replaced by 1) must make M1 equal M0 (r_b = 0, gamma_inf = gamma_inf,N), so the model machinery is shown to bite.

## Deliverable

One table per footing: model, predicted gamma_inf (spread), d_gamma, chi2_0 (p_0), chi2_c (c, p_c), word (no offset), word (contamination), and for the M3 scans the best r_s with its Delta chi2 = 1 range. Results committed after this file, with explicit paths only. Never pushed by this lane.

Limits: at most 4 processes at nice 10, memory under 16 GB, about 80 minutes; whatever is not done is listed as not done.
