# DR4SR1 frozen criteria: which rise-with-separation shape, once a separation-independent baseline is allowed (POST HOC)

Frozen 2026-12-03, before any script of this lane was written and before any number of this lane was computed.
**POST HOC ON POST HOC, information only, no weight for any registered label in either direction.** The registered DR4
wide-binary labels stay UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Canonical (a0 = 9.36e-11) and alt
(a0 = 1.13e-10) footings are never pooled. Rule 6 stays ADOPTED. Nothing is adopted. No sentence of this lane says data
confirm, support, rule out or close anything: it prints measurements, distances from templates and the words below.

The owner's question (relayed): once a separation-independent baseline is allowed, which rise-with-separation shape do the
DR4 data prefer: none (Newton), the "slight boost" predictions on the record, the fitted 1.14 shape, the bare law, or a
hidden-companion shape? And can a slight boost be told apart from companions at all?

## 0. Disclosure: what was seen before freezing

- DR4SX1 in full (`closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/`, RESULT.md, FROZEN_CRITERIA.md, sx1_run.py): its per-bin
  r_b, Newton mock means, Delta per bin, pools (close +0.0377 +- 0.0063, mid +0.0545 +- 0.0090, rise +0.017 +- 0.011), the
  T / bare / COMP / flat-e template columns, and the RUWE-third and 4-arcsec information rows.
- **A hand calculation by the coordinating session on DR4SX1's published bins**, with a flat baseline and bins matched by
  hand to the template tables: chi-squared on 7 bins of 10.5 (no rise), 5.5 (G018 table), 23 (declared shape at 1.137) and
  66 (bare law); without the 5-7 kAU bin 5.0 (no rise) against 2.9 (G018 table). **These numbers were seen before this
  freezing.** The lane is therefore post hoc on post hoc: its words carry no evidential weight and are printed as
  descriptions.
- The template sources: `glm53_push/G018_dr4_binned_prediction.out` (Part B table and the READING paragraph),
  `deepseek_push/FALSIFIER_MATRIX.md` row 1, `closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_HISTORY.md` rows P0,
  P2, P6, S7, S8, and `cs1_harness.py`'s footing constants (T_F = 1.1375 / 1.1575).
- No script of this lane, no sky of this lane and no fit of this lane existed when this file was committed.

## 1. Data, sample and statistic (reused, not rebuilt)

- Sample U of DR4SX1 (23,524 pairs, every pair d < 250 pc, asserted again in code; sha256 d33195d2...), its measured r_b
  (DP8's statistic against DP8's model population extended to 0.3-100 kAU), its mock machinery imported unchanged from
  `sx1_run.py` (orbit pools, conditional sampler, per-pair noise, perspective, conditioning on the cuts that act on noise or
  velocity). The sample is not rebuilt; `sx1_build.py` is not re-run.
- **Fit bins: the 12 bins 0.3-0.5-0.75-1-1.5-2-3-5-7-10-15-20-30 kAU.** The three bins 30-40-50-100 kAU are printed as
  information only and never enter a fit or a word.
- Data vector: Delta_b = r_b(measured) - mean r_b(N) over the main mock skies, N = Newton + noise + perspective, thermal
  eccentricities (DR4SX1's H0).
- Data covariance C_boot: a joint bootstrap over the pairs of U (400 resamples, `default_rng(20261209500)`), all 12 bins
  recomputed per resample with the precomputed model medians (DR4SX1's K5 identity), so the full 12 x 12 matrix is used.
  The per-bin diagonal is printed beside DR4SX1's 100-resample sigma_b as a check (information).
- Mock-mean covariance: C_N / R + C_S / R, where C_N is the sky-to-sky covariance of N's r_b and C_S that of the template's
  sky-by-sky shape (template minus N on the same base draws), R = 64. Total C = C_boot + C_N / R + C_S / R, fixed per
  template (it does not depend on the fitted amplitude).
- Chi-squared: generalised least squares with C, chi2 = r^T C^-1 r at the best fit.

## 2. Templates (each pushed through the same mock machinery; shape S_k(b) = mean r_b(k) - mean r_b(N) per bin)

Velocity factor gamma applied to each mock orbit's true relative velocity (as DR4SX1's T and H2), unless stated.

| key | what | footing |
|---|---|---|
| N | Newton, thermal eccentricities (DR4SX1 H0); S = 0 | free |
| TP6 | declared shape `gamma_of_y(g_N/a0_f, g, y_extN(a0_f))` at the true 3-D separation, g = 1.0725 (canonical) / 1.0900 (alt): the ceiling of the registered derivation chain (row P6, A14(b)) | per footing |
| TP0 | the same shape at g = 1.09, the 2026-07-16 target (row P0); on the alt footing TP0 = TP6 (both 1.0900 at a0 alt) and is computed once, printed under both names | per footing |
| THAT | the same shape at the registered gamma-hat, 1.1375 (canonical) / 1.1575 (alt): DR4SX1's T_f (the "fitted 1.14 shape") | per footing |
| G018t | G018's Part B table as a velocity factor by the pair's catalogue separation s, step per G018 bin: 1.0020 (1-3 kAU), 1.0134 (3-6), 1.0287 (6-10), 1.0386 (10-15), 1.0440 (15-22), 1.0467 (22-30), verified against the file in code; 1.0000 below 1 kAU (outside G018's band, its Newton); 1.0467 above 30 kAU (information bins only) | free (G018 prints the same table on both footings) |
| G018r | G018's READING paragraph: 1.06 at 1-3 kAU rising to 1.105 (the middle of "1.10-1.11") at 22-30 kAU, linear in log s between the G018 bin centres (geometric means), step per G018 bin as for G018t; 1.0000 below 1 kAU; 1.105 above 30 kAU. **The table and the paragraph disagree; both are run and labelled.** | free |
| S8lo / S8hi | Falsifier matrix row 1 (row S8): gamma_v plateau at the band edge 1.047 (S8lo) or 1.11 (S8hi) for s >= 7.4 kAU (the break), 1.0000 below 7.4 kAU (the row gives no gamma_v below the break; this lane's reading, stated) | free |
| BL | the bare law per footing, exactly DR4SX1's H2_f (ARA5's B_M1 via DR4CS1's `cs1_mocks.a5()`) | per footing |
| COMP | the hidden-companion template exactly as DR4SX1: isotropic Gaussian added relative velocity of 0.10 km/s per axis on a random half of the pairs (DR4HC1's best H8 setting) | free |
| (baseline) E | eccentricity direction, footing-free: mean r_b(N with flat eccentricities) - mean r_b(N), DR4SX1's H0_flat | free |

Footing-free templates are fitted on both footings with the same numbers; they are printed under each footing.

**Main skies:** R = 64, seeds `20261205000 + k` with DR4SX1's base draws and, for DR4SX1's hypotheses, its own sub-seeds
`[seed, 77, vi]` (so N, H0_flat, THAT, BL and COMP reproduce DR4SX1's 64-sky means; check K1 below). New templates use
sub-seeds `[seed, 77, 100 + j]`.
**Calibration skies:** 200 per template, seeds `20261209000 + k` (k = 0..199), sub-seeds `[seed, 78, j]`; each sky's
Delta = r_b(sky) - mean r_b(N, main 64). The data covariance C (section 1) is used for every calibration sky.
**Twin skies:** seeds `20261209900 + k` (outside both sets), section 6.

## 3. Fits (per footing; footings never pooled)

Model for Delta_b, three baseline forms, each with A fixed at 1 (the prediction as registered) and A free (shape only):
- (i) Delta_b = b + A S_k(b); b free (one flat offset).
- (ii) Delta_b = f E(b) + A S_k(b); f free (eccentricity mix: Newton thermal plus f x (flat - thermal) per bin).
- (iii) Delta_b = b + c S_COMP(b) + A S_k(b); b and c free (flat offset plus a free COMP amplitude, fitted jointly). Printed:
  A, its marginal error sigma_A(iii), corr(A, c), c. Not run for k = COMP (degenerate) or k = N (A undefined; N under (iii)
  is b + c S_COMP, printed).
For N, (i) and (ii) have only b or f.

Reported per template, footing and form: chi2, dof (12 minus free parameters), delta chi2 = chi2_k - chi2_N (same form;
negative = template nearer the data than no rise), the best-fit baseline, A and sigma_A (A free), and **calibrated p-values**:
p_cal(k) = fraction of the 200 calibration skies planted with template k (A = 1, no baseline planted) whose chi2 under the
same fit is >= the data's chi2. Asymptotic chi2 p-values are printed beside as information only. For delta chi2: the fraction
of N-planted skies with delta chi2 <= the data's (how often no rise looks this much like k) and the fraction of k-planted
skies with delta chi2 >= the data's (how often k looks this much like no rise), information.

## 4. Words (fixed now; printed per template and footing; the headline form is (i))

**W1, the registered size (form (i), A = 1), using p_cal(k) and delta chi2 = chi2_k - chi2_N:**
- **AT THE DATA, AHEAD OF NO RISE**: p_cal >= 0.05 and delta chi2 <= -4.
- **AT THE DATA, LEVEL WITH NO RISE**: p_cal >= 0.05 and |delta chi2| < 4.
- **AT THE DATA, BEHIND NO RISE**: p_cal >= 0.05 and delta chi2 >= +4.
- **STRAINED**: 0.003 <= p_cal < 0.05.
- **FAR FROM THE DATA**: p_cal < 0.003.
For N itself: AT THE DATA (p_cal >= 0.05), STRAINED, or FAR FROM THE DATA.
The same rule is printed for forms (ii) and (iii) as secondary words (under (iii) at A = 1 with b and c free).

**W2, the shape only (form (i), A free):** z0 = A / sigma_A, z1 = (A - 1) / sigma_A.
- **RISE SEEN AT THIS SHAPE**: z0 >= 3. **NO RISE SEEN AT THIS SHAPE**: z0 < 2. **UNDECIDED**: otherwise.
- Qualifier: "SIZE AS PREDICTED" if |z1| < 2; "SIZE BELOW PREDICTION" if z1 <= -2; "SIZE ABOVE PREDICTION" if z1 >= 2.
Printed for forms (ii) and (iii) too (secondary).

**W3, separability from companions (form (iii), A free), per template other than N and COMP:**
- **SEPARABLE FROM COMPANIONS**: marginal sigma_A(iii) <= 1/3 (A = 1 and A = 0 apart by 3 sigma or more after the COMP
  amplitude is marginalised).
- **PARTLY SEPARABLE**: 1/3 < sigma_A(iii) <= 1/2.
- **NOT SEPARABLE FROM COMPANIONS**: sigma_A(iii) > 1/2.
corr(A, c) is printed beside it. This word measures the design's power and does not use the data's values of A.

**W4, the preference per footing (form (i), A = 1), over the set {N, TP6, TP0, THAT, G018t, G018r, S8lo, S8hi, BL, COMP}:**
let k* be the template with the lowest chi2.
- **PREFERRED SHAPE: k*** if p_cal(k*) >= 0.05 and every other template's chi2 >= chi2(k*) + 4.
- **NOT SEPARATED AMONG {...}**: the templates with p_cal >= 0.05 and chi2 < chi2(k*) + 4, if there are two or more.
- **NO TEMPLATE AT THE DATA**: if none has p_cal >= 0.05.

**Slight boost:** in this lane "slight boost" means the templates TP6, TP0, G018t, G018r and S8lo.

## 5. Checks (any failure stops the lane before words)

- K1: N, H0_flat, THAT (T_f), BL (H2_f) and COMP main-sky means equal DR4SX1's `sx1_results.json` predictions ("all"
  subset, 15 bins) to 1e-12.
- K2: the measured r_b of sample U equals DR4SX1's measured r_b ("all") to 1e-12.
- K3: the generic declared-shape boost at g = 1.1375 / 1.1575 equals `cs1_mocks.boost_of("T_canonical" / "T_alt")` bit for
  bit on one sky's draws.
- K4: the G018 table values parsed from the file equal the six numbers of section 2.
- K5: the bootstrap diagonal is within a factor 1.5 of DR4SX1's sigma_b in every fit bin (a sanity check of the
  covariance; the 100-resample SDs themselves carry about 7 % noise).

## 6. Twins (each must bite; 20 twin skies per twin, seeds 20261209900 + k, outside the main and calibration sets)

The baseline is planted physically as a velocity scale on the orbit (factor 1.038 on every pair's true relative velocity),
not added to r_b.
- **TWa, planted G018t plus a 0.038 baseline** (velocity factor 1.038 x gamma_G018t). Fit (i), A free, template G018t.
  Pass: |mean A - 1| < 0.20 (the factor 1.038 scales the rise by 1.038, inside this tolerance) and |A - 1| < 2 sigma_A in
  at least 16 of 20 skies.
- **TWb, planted N plus a 0.038 baseline** (factor 1.038). Fit (i), A free, template G018t. Pass: W2 reads NO RISE SEEN AT
  THIS SHAPE in at least 16 of 20 and |mean A| < 0.20 (information: N's fitted b printed against 0.038).
- **TWc, planted COMP** (DR4SX1's COMP on twin seeds). Printed: in how many of 20 skies the data would "read as a slight
  boost", defined as: some slight-boost template k (TP6 or TP0 on either footing, G018t, G018r, S8lo) gets W1 = AT THE
  DATA, AHEAD OF NO RISE under form (i). Pass mark (the bite): COMP's own W1 under form (i) has p_cal >= 0.05 in at least
  16 of 20 skies AND N's W1 is STRAINED or FAR in at least 10 of 20 (the companion rise is seen). The slight-boost fraction
  is information and is quoted in the answer to "can a slight boost be told from companions".
- **TWd, one bin shifted by 5 sigma**: each TWb sky with bin 5-7 kAU raised by 5 x sqrt(C_bb). Pass: N's p_cal under (i)
  < 0.01 in at least 18 of 20 shifted skies.
Consequences of a failure: TWa or TWb failed -> every W2 word is "NO WORD (twin failed)" with the rule's reading beside it;
TWc failed -> every W3 word likewise; TWd failed -> every W1 and W4 word likewise.

## 7. Information rows (no words)

Fits (i) and (iii) with A = 1 and A free, chi2 and calibrated p (calibration skies give every subset for free), on:
DR4SX1's RUWE cleanest third (RUWE_max <= 1.0127) and top third (> 1.0386), and pairs wider than 4 arcsec. Each subset
uses its own bootstrap covariance, its own N and template means and its own calibration skies. The three bins 30-100 kAU:
Delta and every template printed, never fitted.

## 8. Second path

`sr1_check.py`: an independent short script reading only `sr1_results.json`'s tables (Delta vector, covariance per
template, template shapes) that recomputes the headline form-(i) chi2 values (A = 1 and A free, both footings) with an
independent solver (whitening by Cholesky and `numpy.linalg.lstsq`) and prints agreement to 1e-6.

## 9. What this cannot do (said now)

- r_b is measured against thermal-eccentricity Newton; the separation-independent baseline is exactly the freedom that the
  unknown eccentricity law, a velocity- or mass-scale error, blending and companions can each supply. A rise-with-
  separation measured on top of a free baseline is still a rise in r_b, not a gravity measurement.
- The calibrated p-values use mock skies that contain no companions, no flat eccentricities and no scale errors except as
  planted; their noise is the mock's, the covariance is the data's.
- COMP is one companion setting (DR4HC1's); real companion populations can rise differently with separation.
- The templates G018t, G018r and S8 are tabulated in projected separation by this lane's reading of their sources; S8 below
  7.4 kAU and G018 below 1 kAU are set to Newton here because the sources give nothing there.
- Cuts 12 and 15 are not applied in sample U (DR4SX1); its 2-30 kAU excess is above the registered catalogue's.

## 10. Files and compute

`sr1_skies.py` (main, calibration and twin skies, bootstrap; checkpoints to `sr1_skies_*.npz` in the git-ignored scratch
`real_research/data/widebinaries/dr4_extract_bulk/sr1/`), `sr1_fit.py` (fits, words, twins, information) -> `sr1_results.json`
/ `.out`, `sr1_check.py` -> `sr1_check.out`, RESULT.md. `caffeinate -i nice -n 17 python3 -I -B`, at most 5 processes, under
6 GB. No network, no new data, no pair at d >= 250 pc given a velocity, nothing read under the sealed DR4CS1 shell folder.
Later changes go in an append-only DEPARTURES.md.
