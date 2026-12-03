# DR4EST1 frozen criteria: the anatomy of the two wide-binary estimators (gamma-hat and r_b)

**POST HOC, information only.** No registered word changes: the 250 pc DR4 wide-binary labels and DR4CS1 stay UNDECIDED on
both footings, and the frozen fit stays the registered estimator whatever this lane finds. Nothing is adopted. kappa = 1/2
and 5.41 FITTED; the project's kappa is a different quantity from the frozen fit's free multiplicative nuisance, which this
lane calls "the fit's normalisation" (symbol k below). Canonical (a0 9.36e-11) and alt (a0 1.13e-10) footings are never
pooled. Statistical errors only. No line written by this lane says data confirm, support, rule out or close anything.
This file is committed alone, before any script of the run. Later changes go in an append-only DEPARTURES.md.

## 0. Disclosure (numbers seen before freezing)

Read before this file was written: DR4CS1 RESULT (shell gamma-hat 1.0525 / 1.0450, sigma_fit 0.030 / 0.029, conditioned
Newton references 0.9793 / 0.9788, the fit's normalisation on the shell 1.067 / 1.069, r_b +0.0887 +- 0.0105, near / far
halves 1.15 / 0.98), DR4UX1 RESULT (r_b mid-pool excess +0.0545 +- 0.0090 in its 23,524-pair 250 pc sample U and +0.1071 +-
0.0073 in its 27,418-pair shell sample V; close pools +0.038 / +0.061), DR4TR1 RESULT (central companion population: gamma
Delta +0.034 / +0.107 at 250 pc / shell against data +0.131 / +0.066 canonical; r_b combined mid +0.091), DR4BF1 RESULT (per
group table: 250 pc all gamma Delta +0.131 / +0.145, r_b weighted excess +0.044 +- 0.009; shell all +0.066 / +0.061, r_b
+0.090 +- 0.007; brightness thirds 250 pc -0.055 / +0.269 / +0.141, shell +0.093 / +0.164 / -0.047 canonical), and the
registered 250 pc gamma-hat 1.1375 / 1.1575. The 250 pc sample's own value of the fit's normalisation, the profiles in k,
every leave-one-group-out number and every transfer below are not yet seen.

## 1. Samples (both statistics on the same pairs)

- "250": the registered 250 pc catalogue (7,416 pairs); "shell": the DR4CS1 R catalogue at 250-500 pc (13,111 pairs). Both
  loaded with DR4UG1's `ug1_common.load` / `load_vel` (read-only imports, as DR4BF1 and DR4TR1). DR4UX1's broader U / V
  samples (with 0.3-2 and 30-100 kAU pairs) are not used: the four data numbers of this lane are taken on the registered
  catalogues, where both statistics see exactly the same pairs. UX1's mid-pool numbers are printed beside as information.
- The four data numbers (section 5): gamma Delta (gamma-hat minus the sample's conditioned Newton reference, per footing) and
  r_b excess (DP8 seven-bin r_b minus the mean of the conditioned Newton skies per bin, inverse-variance weighted mean over
  the seven bins with the data's per-bin errors, exactly as DR4BF1) in each sample.

## 2. Estimators

- E-free: the frozen fit (harness `gamma_fit`: the pipeline's bin_medians boot 200, fit_gamma, GRID 0.90-1.50 step 0.0025,
  the k prior from the anchor bins log10 y >= 0.5, profiled). Fit rng: `default_rng(20261233)` for every data fit.
- E-k (fixed normalisation): chi2(gamma; k) = sum over the fit's usable bins (anchors and deep) of
  (med_b - k M_b(gamma))^2 / s_b^2, with s_b the fit's combined data + model error; gamma-hat(k) = argmin on the frozen GRID,
  sigma = half-width of chi2 <= min + 1 (the frozen rule). Check K1: minimising the same chi2 over a fine k grid must
  reproduce E-free's gamma-hat within one grid step on both samples and footings (the anchor prior is the anchors' own
  likelihood in k, so the two are algebraically the same up to a constant).
- The profile: gamma-hat(k) for k on 0.90-1.20 step 0.0025 per sample per footing; the degeneracy direction = the slope
  d gamma / d k of the valley (least-squares line through the profile within Delta chi2 <= 4 of the joint minimum) and the
  correlation of (gamma, k) from the 2-D chi2 surface (Delta chi2 <= 1 region moments).
- The fixed-k refits: (i) k = 1; (ii) k = k_common, the value minimising chi2_250(gamma_1, k) + chi2_shell(gamma_2, k) with
  separate gammas (joint fit, per footing). Each refit is applied with the same k to the sample's conditioned Newton skies
  to give its own reference; Delta = data minus the mean of those skies; sigma = max(sigma_fit, SD over the skies).
- gamma-hat "refined" (lane instrument, information only, used only for the 1 % velocity-scaling responses): the parabola
  through the frozen chi2 at the grid minimum and its two neighbours.
- r_b: DR4CS1 harness `rb_stat` (DP8's registered seven bins 2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU, its own
  bootstrap); excess as in section 1. No normalisation is fitted in r_b.

## 3. Influence (section "which pairs carry each statistic")

Groups per sample (edges from the catalogue's non-velocity columns, printed before any fit):
- S: the seven DP8 separation bins (sep_kAU).
- Y: the fit's eight acceleration bins (log10 g_N / a0 on the pipeline EDGES; per footing; pairs outside the edges belong to
  no Y group). For r_b the canonical-footing Y groups are used.
- M: terciles of M1 + M2. B: terciles of Gfaint (DR4BF1's A thirds).
Operations on each group g, for both statistics: (a) leave the group out (LOO); (b) up-weight it (the group's pairs entered
twice); (c) scale the group's measured velocities by 1.01 (data only, references unchanged; refined gamma-hat).
Influence I_g = Delta(full) - Delta(LOO g), with each Delta against the same subset of the conditioned Newton skies. Its
noise is the SD of I_g over the Newton skies; z_g = (I_g - mean_mock I_g) / SD. "Carries the statistic" = |z_g| >= 3
(printed), and the table lists each group's share of the pairs and its I_g, z_g, the up-weight shift and the 1 % response.

## 4. Inputs (the transfer function), mock skies of each sample

DR4CS1's conditioned skies (cs1_mocks.conditioned_sky, rejection on the builder's noise and velocity cuts; DR4NZ1's orbit
pool) with the planted velocity factor patched in this process only (the file is not edited), and DR4TR1's companion sky
(tr1_gamma.cond_sky, central population, cuts 7, 8, 12 stand-in, 13) imported read-only. Within a realisation every input
shares the orbits, noise and systemic draws (paired). Seeds: sky 20261233000 + k (250), 20261233500 + k (shell); fit rngs
seeded [20261233900 + k, input index, footing index].
- H0: Newton. R = 48 realisations per sample (with every LOO / up-weight subset of section 3).
- U4 / U8: every pair's true relative velocity x 1.04 / x 1.08.
- TP6: the declared shape gamma(y) at 1.0725 canonical / 1.0900 alt (TP6_canonical, TP6_alt), at the true 3-D separation.
- COMP: DR4TR1's central companion population (no velocity factor).
- TAIL: a random 5 % of pairs (drawn per realisation, seeded [sky seed, 31]) with their true velocity x 2.0.
- R = 48 for U4, U8, TP6_canonical, TP6_alt, TAIL; R = 32 for COMP (cost).
Transfer T_i(stat, sample) = mean over realisations of [stat(input sky) - stat(H0 sky)] with its SE; for each statistic:
gamma E-free per footing, gamma E-k at k = 1 and k_common per footing, r_b excess.

## 5. Mixes, verification and the words (per footing; gamma rows use that footing, r_b rows are shared)

- Linear mix: predicted Delta_j = sum_i a_i T_i(j) for the four numbers j (gamma 250, gamma shell, r_b 250, r_b shell), the
  same amplitudes in both samples, a_i >= 0 on grids: uniform scale s in 0-12 % step 0.5 % (transfer interpolated linearly
  through 0, U4 and U8, extrapolated from the U4-U8 segment above 8 %); TP6 amplitude 0-3 step 0.1 (1 = the declared shape);
  COMP fraction scale 0-2 step 0.1 (linear in the central transfer, an approximation, flagged); TAIL fraction 0-20 % step 1 %
  (linear in the 5 % transfer). z_j = (data_j - predicted_j) / sqrt(sigma_data_j^2 + sum a_i^2 SE_ij^2).
- A mix "reproduces" the four numbers if all four |z_j| < 2. Chosen mix: among those that reproduce, the one with the
  smallest max |z_j|; if none, the global chi2 minimum (information).
- Verification: the chosen mix is planted directly in R = 32 new skies per sample (velocity factor = uniform x TP6-shape x
  tail; companions at fraction scale a_COMP with DR4TR1's population; amplitude 0 inputs left out) and the four numbers are
  recomputed; it "reproduces" if all four |z| < 2 with sigma = sqrt(sigma_data^2 + SE^2).
- "Not reached": for each number j, the smallest |z_j| over mixes that keep the other three within 2 sigma (or "no mix fits
  the other three"); a number is not reached if that smallest |z_j| >= 2.
- Data sigmas: gamma, max(sigma_fit, SD over the H0 skies) (as DR4BF1); r_b, the weighted-mean error.

Words (per footing):
- **DISAGREEMENT EXPLAINED BY THE NORMALISATION**: under at least one fixed-k refit (k = 1 or k_common), Delta_shell >
  Delta_250 (the order r_b has) and |Delta_shell - Delta_250| < 2 sqrt(sigma_250^2 + sigma_shell^2). Each refit's outcome is
  printed separately. This word takes precedence; the next condition is printed beside it.
- **DISAGREEMENT EXPLAINED BY THE ESTIMATORS' RESPONSE**: otherwise, if a linear mix reproduces the four numbers and its
  direct verification also reproduces them.
- **DISAGREEMENT NOT EXPLAINED**: otherwise.

## 6. Twins and checks (must bite)

- TW-U (planted uniform scale, U4 and U8): r_b transfer must be >= 3 SE above zero in both samples (PASS / FAIL); what
  gamma-hat (E-free, E-k) does with the same scale is reported as found (absorbed by the normalisation or not).
- TW-B (planted slight boost, TP6): gamma E-free transfer within max(2 SE, 0.02) of the injected 0.0725 / 0.0900 in both
  samples, and r_b transfer >= 3 SE above zero in both samples.
- TW-M (mutated group): R = 24 skies per sample with the brightness third B_1 boosted by the declared shape at 1.40
  (canonical footing a0, the other thirds Newton); for each statistic and sample the LOO z of section 3 (against the H0 skies)
  must put B_1 as the largest |z| of the B family with |z| >= 3 in at least 80 % of skies.
- K1 (section 2) and K2: the data's E-free gamma-hat must equal DR4BF1's full-sample values (1.1375 / 1.1575 and the
  shell's) within one grid step, and r_b excess DR4BF1's +0.044 / +0.090 within 0.002.
- Second path: a wrapper in this folder imports the frozen pipeline read-only and replaces only its catalogue-level
  `run_fit` so that, after the frozen bin medians (same rng consumption), it also prints the E-k fits at k = 1 and k_common;
  the pipeline's own command line (`--catalog` on CSV copies of each sample written to session scratch) is then run once per
  sample. PASS if each CLI fixed-k gamma-hat is within max(0.0025, sigma / 2) of the main path's.
- If TW-U's r_b bite, TW-B, TW-M or K1 fails, the lane reads **NO WORD (twin failed)** and the rule's word is printed beside
  it as information. A second-path FAIL is reported and does not by itself change the word.

## 7. Compute and files

`caffeinate -i nice -n 17 python3 -I -B`, at most 3 worker processes, one json part per realisation (reruns skip finished
parts). Skies, CSV copies and parts live in session scratch, not in git. Committed: this file, DEPARTURES.md, the scripts,
compact outputs (.out / .json), RESULT.md.
