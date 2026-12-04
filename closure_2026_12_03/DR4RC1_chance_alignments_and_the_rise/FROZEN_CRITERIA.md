# DR4RC1 frozen criteria: do residual chance alignments carry the far sample's rise of the excess? (POST HOC)

Frozen 2026-12-04 (about 02:15 UTC; lane folder dated 12-03 as assigned), before any script of this lane was written and
before any number of Q1-Q4 was computed. Only row counts and column names of the inputs were read.
**POST HOC, not blind, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels (UNDECIDED on both footings) and DR4CS1's registered word (UNDECIDED) are untouched. kappa = 1/2 and
5.41 FITTED. Canonical and alt footings are never pooled (no footing enters this lane's words; the statistic is r_b against
thermal-eccentricity Newton). Rule 6 and P9 stay ADOPTED. Nothing is adopted. No sentence of this lane says data confirm,
support, rule out or close anything; the boost reading and the contamination reading are given at equal strength.

## The question

DR4ZX1 took the hidden-companion share out of the rise (R0 = R - c L per sample, c from DR4TR1's model). What is left sits
almost entirely in the far sample V (250-500 pc): V +0.042 +- 0.011, U (within 250 pc) +0.002 +- 0.011. Residual chance
alignments (unbound pairs that pass every cut) have a per-pair rate that grows with separation and with distance, sit
mostly in the wide pool, and each one carries a velocity difference far above the orbital one. Do they carry V's rise?

## 0. Disclosure: what was seen before freezing (this lane is NOT blind)

- DR4ZX1 in full (RESULT.md, FROZEN_CRITERIA.md, zx1_run.py, zx1_results.json): per-sample R0 (U +0.0016 +- 0.0110,
  V +0.0422 +- 0.0114 tot), unstratified pools (U close +0.0374, wide +0.0518, rise +0.0144 +- 0.0110; V close +0.0584,
  wide +0.1085, rise +0.0501 +- 0.0103), c_U 0.265, c_V 0.124, all-pairs R - c L +0.0227 +- 0.0075.
- DR4UX1 criteria and D-UX1-01 (V's R_chance < 0.01 cut applied only at 2-30 kAU; R = 0 written for V's 0.3-2 kAU rows in
  the copy `asx1_sample_V_copy.csv`, flagged `R_new` = 1).
- DR4UX2's RESULT.md, including its table of expected chance pairs among kept V pairs (sum of R): 0.23 over the five close
  bins (10,944 pairs), 4.89 over 2-30 kAU (15,360 pairs). So the size of V's R sum in the wide pool is known before freezing.
  DR4UX2 computed R for V's close and far pre-cut rows (its `work/ux2_sample_V.csv`, `work/ux2_R_all.npz`); this lane reads
  those (read-only).
- DR4VAR1's table row L1 (R_chance < 0.001 ladder on the registered 2-30 kAU sample: gamma-hat 1.2225 / 1.2125 vs base
  1.1400 / 1.1525) and the brief's statements (stability requirement failed at the R_chance < 0.001 rung; DR4VAR1 found
  tighter variants move toward Newton). DR4CT1's RESULT.md (excess follows the fainter star's magnitude better than angle).
- The builder's code (`prep_2026/gaia_dr4_prep/catalog_builder/build_catalog.py`, stages C, E, F, G), the frozen pipeline's
  cut list, `sf1s_stage_f.py`, and the shell's stage-F record (22,909 needed pairs, 22,671 with R < 0.01). No per-pair R,
  shifted-pair count, velocity, r_b or Delta of this lane had been formed.

## 1. R_chance: definition (read from the code) and what its mean is

- R = N_s(x) / N_c(x) (El-Badry et al. 2021 eq. 8 and App. A, as the builder implements it): x is the pair's 7 features
  (log10 theta, 4/parallax1, 4 sigma_dplx, 4 log10 Sigma_18, v_perp1/50, |dplx|/sigma_dplx, 2 erf(z) with
  z = (dmu - dmu_orb) / sigma_dmu); N_c is the Gaussian-KDE density (bandwidth 0.2) of the candidate pairs (stage D, s < 200
  kAU) times their number, leave-10 %-out; N_s is the KDE density of the chance pairs of the 30 shifted realisations
  (stage E: every star shifted by 0.5 deg, pair search re-run with the same parallax and proper-motion cuts, each found pair
  kept with probability 1/2), times their number, divided by 30.
- The velocity-difference cut that every candidate (and every shifted pair) passes is the pair search's
  dmu < dmu_orb + 2 sigma_dmu with dmu_orb = 0.44428 plx^1.5 theta^-0.5 mas/yr (the escape-speed bound for 2.5 Msun, i.e.
  vtilde up to about sqrt(5 / M_tot) plus errors); there is no catalogue-level vtilde cut (the estimator caps at VTCAP 6.0).
- Hence R is the expected fraction of chance alignments among candidates at that feature point, and the sum of R over a set
  of candidates is the expected number of chance alignments in it, **if** (a) the KDE ratio is calibrated and (b) the cuts
  that are not features (G < 17, |b| > 15, distance window, parallax S/N, parallax consistency, mass range, RUWE, ipd) do
  not change the chance-to-real ratio at fixed features. The mean of R over kept pairs is then the expected contaminating
  fraction. The conversion this lane uses is a calibration factor measured directly (section 2).

## 2. Inputs and the control catalogue (no network; read-only)

- Sample U: `real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv` (23,524 pairs, `R_chance` at every
  separation). Sample V: `_external_data/dr4zx1_inputs/asx1_sample_V_copy.csv` (27,418 pairs); its 2-30 kAU `R_chance` is
  stage F's; for its rows with `R_new` = 1 (0.3-2 and 30-100 kAU) R is taken from DR4UX2's `work/ux2_sample_V.csv` by the
  pair's two source ids (count of rows not found printed; those get NaN and leave the R-based numbers). Per-pair vtilde,
  masses and the Newton skies (H0 arrays of `asx1_skies_[UV].npz`, 64 per sample) and the per-star AEN / ipd_gof table
  (`asx1_t2b_asa.fits`) come from `_external_data/dr4zx1_inputs/` through ASX1's `load_sample` and DR4ZX1's machinery
  (imported, unchanged). Model medians: `extended_model("thermal")` as in DR4ZX1.
- Control catalogue (on disk): U: `real_research/data/widebinaries/dr4_extract/stage_E.npz` (30 realisations; read-only, the
  live extract is never written), its `stage_A.npz` and `stage_F.npz`. V: `real_research/data/widebinaries/dr4cs1_shell/
  stage_E/stage_E_rNN.npz`, the side root's `stage_A.npz`, the shell's `stage_F/stage_F.npz`, DR4UX2's `work/ux2_R_all.npz`.
- **Pre-cuts** (this lane's re-implementation of the frozen cuts that do not need R, RUWE, ipd, RV, NSS or the triple
  search, written so that the shifted separation can be passed in): |b| > 15 (star a), G < 17 both, distance window
  (U d < 250, V 250 <= d < 500 pc, d = mean of 1000/plx), plx S/N >= 40 both, |d1 - d2| < min(4 sigma_d, 8), 0.3 <= s < 30
  kAU (s = 1000 / plx_a x theta), 0.464 < M_tot < 4.31 (wbp.mass_of_MG). Shifted pairs use stage E's shifted theta.
  Control velocity set = shifted pairs passing the pre-cuts and RUWE < 1.4 both and ipd_frac_multi_peak <= 2 both (the RV
  screen, A_V, NSS and triple cuts are not applied to shifted pairs; said in the result).
  Check KC1: every pair of U and of V at 0.3-30 kAU is a candidate passing the pre-cuts (count matched by source ids;
  misses printed). Check KC2: R of U's pairs equals the extract stage F's R for the same pair (max relative difference
  printed; must be < 1e-9). Check KC3 (V): every pre-cut candidate at 0.3-30 kAU has a finite R (stage F or DR4UX2).
- **Calibration factor** kappa_{s,pool} (sample s, pool close 0.3-2 / wide 2-30 kAU), and per bin as information:
  kappa = (shifted pairs passing the pre-cuts, summed over 30 realisations, / 30) / (sum of R over candidates passing the
  pre-cuts), with its Poisson error from the shifted count. This is the direct check of R's calibration on the cut sample.

## 3. Statistic (DR4ZX1's, unchanged)

Bins (kAU) 0.3-0.5-0.75-1-1.5-2 | 2-3-5-7-10-15-20-30. r_b = median(vtilde < 6) / model median - 1; Delta_b = r_b(subset)
- mean of r_b over the 64 Newton skies (same pairs, each sky's own mock s); sigma_b^2 = bootstrap (200) + SD_N^2 / 64.
Close pool C, wide pool W, level L (all 12 bins), rise R = W - C: inverse-variance weighted, exact linear-combination errors
(DR4ZX1's `pools`). "U + V" = inverse-variance combination of the two samples' numbers; samples never mixed in a bin.

## 4. Questions and their exact computations

- **Q1** per sample per bin: n kept; sum of R over kept pairs and its mean (expected chance fraction, as R stands);
  kappa per bin and per pool; the corrected fraction kappa_pool x mean R; shifted pairs per realisation passing the
  pre-cuts; sum of R over pre-cut candidates. Also the vtilde distribution of the control velocity set per bin (median,
  quartiles) against the uniform-disk expectation (median of vtilde / vtilde_orb,max = 0.707) as information.
- **Q2 dose-response (wide pool only):** inside each wide bin of each sample, terciles of R by rank (stable order; T1 lowest
  R, T3 highest). W per tercile; trend = W(T3) - W(T1), sigma = sqrt(sigma_W3^2 + sigma_W1^2); z = trend / sigma. Per
  sample and U + V (inverse variance). The close pool is not stratified.
- **Q3 forward model:** for each of the 64 Newton skies of a sample, every pair j whose R is finite becomes a chance pair
  with probability p_j = min(1, k kappa_{s,pool(j)} R_j) (k = 1 for the primary; information also kappa = 1); its mock
  vtilde is replaced by a value drawn from the control velocity set of the same sample and the same separation bin (if a bin
  has fewer than 30 control pairs, adjacent bins are merged until it has 30). The planted sky's r_b minus the unplanted
  sky's r_b per bin, averaged over 64 skies, is the forward model's Delta_b (MC error = SD / 8). Pooled with the data's
  sigma_b into W, C, L, rise and R0 = rise - c_s L (c_U 0.265, c_V 0.124, DR4ZX1's central values). Printed per bin for U
  and V; rise for U and V against the measured rise per sample; D = FM rise(V) - FM rise(U) against the measured V - U
  difference in rise (+0.0357) and in R0, M = R0_V - R0_U = +0.0405 +- 0.0158 (DR4ZX1 per-sample R0, tot errors); the FM's
  R0 per sample against DR4ZX1's. Seeds 20261250000 + 100 x sample + sky.
- **Q4 tight rungs:** keep wide-pool pairs with R < 0.001, and separately R < 0.0001 (close pool unchanged; V's close
  pool keeps all its pairs as before). Per sample and U + V: level L, rise, R0 = rise - c L (unstratified, as DR4ZX1's
  "all pairs" reading; stat error and DR4ZX1's c-range systematic), wide-pool pairs kept. Baseline (no rung) printed beside.
- **Information (cannot settle, said now):** hidden companions and chance alignments can both sit in the same pairs (faint,
  distant, wide), so a dose-response trend with R is not by itself proof of chance alignments, and its absence is not proof
  that the rise is a boost. Printed: Spearman correlation of R with DR4ZX1's cleanliness score Q over the wide pool, per
  sample; Q2 repeated inside the two Q halves (split at each wide bin's median Q, per sample), each half's trend and the two
  halves combined (inverse variance).

## 5. Words (for V, and for U + V)

D and its MC error from Q3 (primary, k = 1); sigma_M' = sqrt(0.0158^2 + MC_D^2). z_tr = trend z of Q2 (V for the V word,
U + V for the U + V word).
- **CHANCE ALIGNMENTS CARRY THE FAR SAMPLE'S RISE:** |D - M| < sigma_M' AND z_tr >= 3 AND all twins pass.
- **CHANCE ALIGNMENTS CARRY PART OF IT:** not the above, and (D >= M / 3 OR 2 <= z_tr < 3).
- **CHANCE ALIGNMENTS DO NOT CARRY IT:** D < M / 3 AND z_tr < 2.
- **NO WORD (twin failed)** if any twin misses its pass mark; the rule's bare output is then printed as information only.

## 6. Twins (pass marks stated first; 10 seeds each, sky i = 0..9, reference = mean of the other 63 skies, its errors
bootstrap + SD_N^2 / 63; terciles as in Q2 on the real R values; pass = 8 of 10)

- Planted rate for TCa / TCc: k_tw = clip(M / D, 1, 100) (k_tw = 100 if D <= 0): the rate at which the forward model would
  give V - U = M, so the twin asks whether this lane would see chance pairs if they carried the difference. Planting seeds
  20261251000 + 1000 x twin + 100 x sample + i.
- **TCa:** plant chance pairs at k_tw into sky i (both samples). A seed passes if (a) for U and for V, |W_i - W_exp| <
  2 sigma_W,i, with W_exp the forward model's wide-pool Delta at k_tw (mean over the 64 skies), AND (b) the trend is >= 2
  sigma for V and for U + V.
- **TCb:** sky i unplanted. A seed passes if |z| < 2 for the trend of V and of U + V.
- **TCc (mutant):** TCa's planted skies, with R shuffled among pairs inside each separation bin (seed 4243 + i) before the
  terciles are formed. A seed passes if |z| < 2 for the trend of V and of U + V.
- Second path `rc1_check.py`, written separately (imports nothing from this lane's main script, DR4ZX1 or ASX1): own vtilde in
  SI from the catalogues, own R join for V, own within-bin terciles (scipy rankdata), own medians against DR4UX1's
  `modmed_W`, own Newton means from the sky arrays, own bootstrap (seed 4242, 200). Recomputes Q2's trend for U, V, U + V.
  Pass: |difference| < 0.003 in each and sigma within 20 %.

## 7. What this cannot do (said now)

- R's calibration factor rests on shifted pairs that get the star-level cuts but not the triple, cluster, RV, A_V or NSS
  cleaning; the factor is measured over all pre-cut candidates, while kept pairs sit at R < 0.01 where the KDE ratio may be
  calibrated differently. The forward model's velocities come from shifted pairs without the R < 0.01 selection (R's
  2 erf(z) feature down-weights pairs near the velocity bound; the bias, if any, is toward larger chance velocities, so the
  forward model is generous to the chance reading).
- Chance pairs and hidden companions can share pairs (section 4). The Newton skies hold no chance pairs; planting acts after
  conditioning (no re-conditioning). Statistical errors and the stated MC errors only.
- POST HOC and not blind: DR4ZX1's per-sample R0 and DR4UX2's V sums of R are known.

## 8. Files and compute

`rc1_control.py` (control catalogue, calibration, control velocity sets; small output `rc1_control.npz/.json/.out` in this
folder), `rc1_run.py` (Q1-Q4, twins, words; `rc1_results.json/.out`), `rc1_check.py` (second path; `rc1_check.out`),
RESULT.md, DEPARTURES.md (append-only). `caffeinate -i nice -n 17 python3 -I -B`, at most 3 processes, under 3 GB. No
network. Local commits with explicit paths: this file alone first. Never push.
