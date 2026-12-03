# DR4MJ1 FROZEN CRITERIA: joint odds, form B against LCDM's halo predicted in advance, over four Gaia DR4 Milky Way probes

**POST HOC CONSOLIDATION: every input below has been seen, and each lane's own word is known (rotation curve LEVEL,
vertical force LEVEL, outer RR Lyrae slope LEVEL (FRAGILE), quasar glide PREDICTED HALO PREFERRED with a red-team note
that its exclusion of form B does not survive a direct-V_c reading).** Information only: DR4MJ1 changes no registered
label and no lane label. Nothing is adopted; form B stays the adopted form; kappa = 1/2 and the share 5.41 are FITTED;
Rule 6 stays ADOPTED; footings (canonical a0 9.36e-11, alt 1.13e-10) are never pooled. The rotation curve and the
vertical force are self-built by this project and so are not independent of the theory's author.

Written 2026-12-03 and committed alone, before any script of this run exists and before any joint number has been
computed. The id DR4MJ1 was free (`ls closure_2026_12_03/`; `git log --all --format=%s | grep -c DR4MJ1` = 0); MWJ1
(2026-11-12) is a different lane. Asked for: the owner's "differentiate statistically the chances it is form b and
chances it is acdm", relayed by the coordinating session.

**Disclosed before this file:** a feasibility check in a scratch folder (not in the record) reproduced per-probe
numbers only (no joint number, no product of probes): the sealed form B and halo curves at R0, 30 and 60 kpc match the
QAC1 and OCR1 bands (to 0.08 km/s and 4 decimals in slope); the KZD1 vector chi2 rebuilt from its stored per-cell
bootstrap sigma plus its eight stored systematic vectors gives RM-v 2.935 / 2.883 and halo 2.479-2.642 against stored
2.982 / 2.929 and 2.519-2.681 (Delta -0.456 against stored -0.463; the difference is the bootstrap's off-diagonal
covariance, which KZD1 did not save).

## 1. Inputs, pinned (base commit 7d19a02cf5; every later run checks the sha256 prefixes below and stops on mismatch)

| probe | lane, last commit | file read (sha256 prefix) | what enters |
|---|---|---|---|
| C: rotation curve, 39 points, 6.25-26.91 kpc | LFL1 scorer 5894ebe043 (`closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py`, 32ca3d1f9f3f0f90) importing MWB1 7fb6d6312f; MWD1 5a077fd7bf (odds reference) | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json` (commit 06cbd3ce2f; d0a4780b5c06ea0a) | R, V, sigma_stat (A2.8 registered errors), norm_frac |
| K: vertical force K_z, 9 twin-validated cells (D6) | KZD1 7ff0de6305 | `closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_dr4.json` (6066389e6a286b10); `kzd1_predictions.json` (11ff66f712c1e675) | Kz_grid, Kz_grid_stat, the eight systematic vectors; model K_z grids at five s values |
| O: RR Lyrae halo slope s over 20-80 kpc (H1, A2-corrected) | OCR1 c0d0fe2a42 (DR4 result run BEFORE the BHB cross-match landed, D6; that lane still waits on one cross-match) | `closure_2026_12_02/OCR1_outer_curve_cepheids_rrlyrae/ocr1_dr4_prexm_results.json` (22edf528cb9599d7) | headline s_corr, sig_corr |
| Q: the Sun's acceleration from the quasar glide | QAC1 7e57664522 (result 6c969a0b2c, red team 7e57664522) | `closure_2026_12_02/QAC1_quasar_solar_acceleration/qac1_dr4.json` (c43556a0cf1a2235) | score.g_R, score.sigma_total, budget s_stat, s_lmax, s_mag |

No network, no new data, nothing written into any of these folders.

## 2. The two predictions (as each lane fixed them; nothing refitted)

- **Form B** = RM-v of CFG553 (sealed), per footing, the reading MWB1, LFL1, QAC1 and KZD1 (lfl_RMv) all score.
- **Halo predicted in advance** = LFL1's halo: M200 in {0.85, 1.01, 1.17, 1.38}e12, Dutton & Maccio c(M), Cautun+20
  contraction, f_b 0.157; one curve for both footings. KZD1's LCDM_predicted M0-M3 are the same halo (its K2 check).
- Model values per probe: C from MWB1 `Sealed.curve` / LFL1 `Halo.curve` on the measured radii (as LFL1); Q as
  g = V_c(8.122 kpc, model frame)^2 / R0 from the same curves (QAC1's definition); O as ln(V60/V30)/ln 2 from the same
  curves (OCR1 A1's definition); K from kzd1_predictions.json, linear in s between its five nodes (KZD1's rule).

## 3. Shared nuisances, treated once

| nuisance | grid and prior | probes that share it |
|---|---|---|
| baryon scale s (stars x s over the census band) | LFL1's 201 values, 0.895-1.105, uniform | C, K, O, Q (both models) |
| halo mass M200 | the four masses, equal weights | C, K, O, Q (halo only) |
| R0 | {8.122, 8.178, 8.275, 8.34} kpc (the record's set), equal weights | C (radii rescaled as LFL1) and Q (g = V^2 / R0); K and O enter at their analysis R0 (their stored outputs carry no R0 dependence) |

The circular-speed normalisation of the curve (its rank-1 term) is a measurement systematic of the curve alone (no other
probe uses the curve's speeds) and stays inside C's covariance as LFL1 has it. Each lane's model floor stays as that lane
froze it (C 2 % of V, K 5 % of K_z, Q 4 % of g inside its sigma_total, O none); floors are treated as independent between
probes (stated assumption). Given (s, M, R0) the four measurements are treated as independent (stated assumption; known
link: KZD1's rotation correction uses the curve's inner slope beta, whose stored systematic shift is zero).

## 4. Likelihoods, exactly as each lane scores

chi2 only (no covariance determinant), L = exp(-chi2 / 2):
- C: LFL1/MWB1 chi2, C = diag(sigma^2 + (0.02 model)^2) + (norm_frac V)(norm_frac V)^T, at every s of the grid (MWD1's
  vectorised form, checked against MWB1.chi2_min).
- K: KZD1 chi2_vec on the nine D6 cells, measurement covariance + diag((0.05 model)^2). The measurement covariance is
  rebuilt as diag(Kz_grid_stat^2) + sum of outer products of the eight stored systematic vectors (the bootstrap's
  off-diagonal part was not saved; disclosed above). Form B = RM-v.
- O: ((s_corr - slope_model) / sig_corr)^2; its profile minimum over the band is OCR1's d^2.
- Q: ((g_R - g_model) / sigma_total)^2 with QAC1's frozen sigma_total (4 % floor included); its profile minimum over the
  band is QAC1's d^2.
Per probe and per footing, printed: Delta = min chi2_halo - min chi2_formB (profile over s, M), the profile likelihood
ratio exp(Delta / 2), and the Bayes factor BF = <L_F>_{s} / <L_L>_{s,M} (uniform priors), each at the lane's analysis
R0 (C 8.178, Q 8.122) and marginalised over R0. The determinant variant is printed for information only.

**Joint:** chi2_J(s, M, R0) = sum of the probes' chi2. BF_J = <L_J,F>_{s,R0} / <L_J,L>_{s,M,R0}; Delta_J(R0) = min over
(s, M) of chi2_J,L - min over s of chi2_J,F at each R0. Two joints: **J4** = C + K + O + Q; **J3** = C + K + O.
**Product comparator (wrong on purpose):** the per-probe BFs, each marginalised over its own copy of s, M and R0, multiplied.

## 5. Words (LFL1's convention and thresholds, unchanged)

Per joint and footing: BOTH EXCLUDED if both p < 0.0027 (p of the joint's minimum chi2 with N = number of scored points:
J4 50, J3 49); else FORM B PREFERRED if Delta_J >= +9; PREDICTED HALO PREFERRED if Delta_J <= -9; else LEVEL. The word must
be the same at all four R0, else LEVEL (R0 dependent).

**J3 carries the word.** Why, fixed now: QAC1's red team shows the glide sits 20-28 % above every direct V_c(R0)^2 / R0
for every model, so the mapping g_R = V_c^2 / R0 that turns the glide into a model prediction is in doubt for both
models; a probe whose model mapping is in doubt should not carry a combined word. Disclosed plainly: this choice is
made knowing that QAC1's lane word is halo-side, so dropping it moves the word's input toward form B; J4 is printed with
equal prominence beside it, and if J3 and J4 give different words the result's first line says so.

## 6. Calibration (posterior-predictive mocks)

Per joint, footing and truth (form B true; predicted halo true): 2,000 mocks (seeds fixed in the code). Truth nuisances
are drawn from that joint's posterior on the real data under that truth (s, R0; and M for the halo). Noise: C from its
registered per-point sigma plus a common normalisation of norm_frac; K from its rebuilt measurement covariance; O from
sig_corr; Q from sqrt(s_stat^2 + s_lmax^2 + s_mag^2). Model floors are the scorers' and are not drawn (MWD1's convention).
Each mock is scored exactly as the data (both BF_J and the word). Reported:
(a) calibrated odds for the observed ln BF_J with a stated 1:1 prior: f_F(ln BF_obs) / f_L(ln BF_obs) from Gaussian
    kernel densities (Scott's bandwidth) of ln BF_J under each truth, and P(form B) = odds / (1 + odds); if the observed
    value lies beyond both mock ranges, the tail fractions are printed instead;
(b) power: the fraction of mocks giving FORM B PREFERRED when form B is true and PREDICTED HALO PREFERRED when the halo is
    true, with the wrong-side rate beside each.
Mocks cannot carry a model-mapping failure of the kind QAC1's red team found; stated with the numbers.

## 7. Twins that must bite (pass conditions fixed now)

- T1 form-B universe: noise-free data = form B at s = 1.000, R0 = 8.178: Delta_J > 0 and ln BF_J > 0 for J3 and J4,
  both footings. Also the median ln BF_J of the form-B-true mocks > 0.
- T2 halo universe: noise-free data = the halo at M = 1.17e12, s = 1.000, R0 = 8.178: Delta_J < 0 and ln BF_J < 0, both
  joints and footings. Also the median ln BF_J of the halo-true mocks < 0.
- T3 shared nuisances matter: on the data, |ln BF_product - ln BF_J| >= 0.1; and over the mocks (both truths pooled,
  1:1) the product's mean |ln BF| exceeds the joint's and its log-loss (mean -ln P(true model)) is worse. All three, both
  joints and footings, else T3 fails and is reported as failed.
- T4 mutated data point: a copy of the curve file with the 16.24 kpc point x 1.10, written to a scratch folder, must
  stop the run at the sha256 pin (caught); the same copy scored with the pin bypassed must move ln BF_J3 by >= 0.1.
- T5 independent second path: a separate script (explicit full-covariance inverses, own interpolation, own sums) must
  reproduce ln BF_J and Delta_J (each R0) for J3 and J4 on both footings to 1e-6.
- K checks (reproduce the lanes): C Delta -0.48 / +0.23 and chi2-only BF 2.35 / 3.41 at R0 8.178 (tolerance 0.01);
  K Delta within 0.05 of -0.463 / KZD1's alt value; O d_B 2.82 / 2.72 and d_L 3.27 (0.01); Q d_F 3.92 / 3.08 and
  d_L 1.25 at R0 8.122 (0.05, the band uses the sealed nodes, this lane the 201 grid).
A failed check is reported as failed; nothing is retuned after the joint number is seen. Changes go in DEPARTURES.md
(append only).

## 8. Compute

`caffeinate -i nice -n 17 python3 -I -B`, at most 5 worker processes, peak memory under 6 GB, checkpoints on disk;
DR4CS1 has priority on this machine.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
