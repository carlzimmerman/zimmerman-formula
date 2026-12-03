# DR4AN2 -- frame-consistent direction split on both DR4 samples (FROZEN CRITERIA)

Written 2026-12-03, before any new split was computed. Committed alone before any code of this lane runs on data.
Later changes go only in an append-only `DEPARTURES.md`.

**Status: POST HOC, INFORMATION ONLY.** No registered word changes: the 250 pc labels and DR4CS1 stay UNDECIDED on both
footings, and the registered anisotropy lines (checklist item 5, Amendment 2(f) / 10(d2)) stay without a reading. Nothing
here may say that data confirm, support, rule out or close anything. Nothing is adopted. kappa = 1/2 FITTED. Canonical
(a0 = 9.36e-11) and alt (a0 = 1.13e-10) footings are never pooled. Fit errors are statistical (plus the permutation
scatter defined below); the registered systematic error for the main fit does not exist.

## 0. Disclosure (what was seen before this file)
- DR4AN1 (closure_2026_12_02/DR4AN1_split_direction_null/RESULT.md): the registered split mixed a celestial-north position
  angle with a Galactic-north bearing; with one frame (its block N5) the 250 pc split was -0.0175 +- 0.0911 (canonical) /
  +0.0250 +- 0.0946 (alt), n_par 3,733, and those numbers were seen.
- DR4CS1 RESULT (shell gamma-hat 1.0525 / 1.0450, UNDECIDED), DR4UX1, DR4UG1 (union Delta +0.109 +- 0.047 / +0.102 +- 0.037),
  DR4OF1 (companion term (d): sigma_d 0.100 km/s per axis, added mass 0.26, carriers by RUWE rank), DR4SX1 (close pool) and
  DR4CP1 results were read. No split by direction on the shell or on the union was seen by this lane.
- The frozen pipeline's comment block and the preregistration (Amendment 10(d2), check E5) state a registered sample-level
  projected split of +0.0013 to +0.0046 for the full MG solve (perpendicular larger); seen, quoted as a cross-check only.

## 1. Geometry (one frame for everything)
- Per pair: line of sight n from (l_gal, b_gal); local celestial east/north E = unit(NCP x n), N = n x E with the NCP at
  (l, b) = (122.93192, 27.12825) -- the frame of the catalogue's `pa_deg` (east of celestial north).
- Field direction t: toward the Galactic centre, t = (1, 0, 0) in Galactic Cartesian coordinates (the project's actual-field
  reading fixes the magnitude g_ext; its direction is toward the Galactic centre, as in the pipeline and DR4AN1).
- Bearing of the projected field PA_t = atan2(t.E, t.N); psi = |wrap(pa_deg - PA_t)| folded to [0, 90 deg].
- Classes (DR4AN1's fold and threshold): PARALLEL if psi < 45 deg, PERPENDICULAR otherwise. c2 = cos^2(psi).
- In the mocks the true 3-D separation of each mock orbit is s3 = u (sin pa E + cos pa N) + zl n (DR4NZ1 pool: u projected,
  zl line-of-sight offset of star 2), and mu3 = s3_hat . t.

## 2. Gate K0 (before anything new)
Run the frozen pipeline's own `main()` on the registered 250 pc catalogue inside this lane's harness with
`anisotropy_split` wrapped to record the generator state (DR4AN1's method, nothing re-implemented); with the section-1
classes the re-classing route must give n_par = 3,733 and, to all four printed decimals, DR4AN1 N5's numbers: canonical
par 1.1350 +- 0.0662, perp 1.1175 +- 0.0625, split -0.0175 +- 0.0911; alt par 1.1350 +- 0.0687, perp 1.1600 +- 0.0650,
split +0.0250 +- 0.0946. If K0 fails nothing new is reported as a number.

## 3. Samples and fits
- "250": the 7,416 registered pairs; "shell": the 13,111 DR4CS1 pairs (250-500 pc; DR4UG1's loaders, read-only);
  "union": both (second path only). Each sample is a separate measurement; never pooled in one fit except the second path.
- Fit: the frozen pipeline's run_fit maths (DR4CS1 `gamma_fit`: bin_medians boot 200, fit_gamma on GRID), PARALLEL then
  PERPENDICULAR from one generator. 250 sample: the generator state recorded by K0 (so the 250 split equals DR4AN1 N5).
  Shell and union: `default_rng(20261210)`; mocks: `default_rng(20261211000 + k)`.

## 4. Statistics
(a) split = gamma_perp - gamma_par per sample and footing. Delta = split_data - mean split of the Newton mock skies (H0).
    Error sigma = max(quoted hypot of the two fit errors, SD of the data split over 100 permutations of `pa_deg` among the
    pairs of that sample, seed 20261212). Combined (both samples) = inverse-variance weighted mean of the two Deltas.
(b) r_b split = weighted-mean r_b(PERP) - weighted-mean r_b(PAR) at 2-30 kAU (DP8's seven-bin r_b, DR4CS1 `rb_stat`),
    Delta vs H0 mocks, error as in (a). At 0.3-2 kAU: only the 250 pc close pool exists (DR4SX1's sample U, pairs with
    0.3 <= s < 2 kAU, read-only); statistic = inverse-variance weighted mean over DR4SX1's five close bins of
    ln median vtilde(PERP) - ln median vtilde(PAR) (bootstrap 200 errors), reference and error from 100 `pa_deg`
    permutations (no mock exists for it; disclosed). Shell at 0.3-2 kAU: NOT AVAILABLE (no close pool built).
(c) Continuous: per sample and footing, four equal-count bins of c2; gamma per bin; weighted least-squares slope of gamma
    on the bin's mean c2; Delta-slope vs H0 mocks; error = max(LS error, permutation SD). Perpendicular larger <-> slope < 0.
(d) Null controls on the data (raw splits, no mock reference): the field direction replaced by 20 directions uniform on the
    sphere (seed 20261213), and by t rotated 90 deg about the Galactic pole, (l, b) = (90, 0). Reported per sample and
    footing with the angle of each random direction from the Galactic-centre axis.

## 5. Predictions (mock skies; DR4CS1 conditioned Newton mocks `conditioned_sky`, R = 64 per sample, common random numbers)
Hypotheses (velocity factor at each mock orbit's true 3-D separation r3 and mu3):
- H0: Newton (+ noise + perspective + selection conditioning).
- BARE_f: the bare law with its external-field kernel, ARA5's `B_M1(foot, r3, Mt, mu3)` (CW1 solver, field magnitude
  GEXT_PHYS), symmetrised 0.5 (B(mu3) + B(-mu3)) because the statistic is axial; factor sqrt(B).
- BAREAVG_f: the same kernel's sphere average (`avg=True`, what DR4CS1 / DR4UG1 use): isotropic, expected split zero.
- TP6_f: the slight-boost template as built, gamma_of_y(y, 1.0725 / 1.0900, y_extN): ISOTROPIC as built (no direction
  term), so its predicted split is zero by construction; computed anyway.
- TP6D_f (derived, not a built template): TP6's amplitude with the bare kernel's angle shape,
  factor = 1 + (g_TP6 - 1) (sqrt B(x, mu3) - 1) / (sqrt B_avg(x) - 1), with the ratio set to 1 where sqrt B_avg - 1 < 1e-6.
- COMP: Newton + DR4OF1's term (d) alone: a pair carries a companion if U(0,1) < its RUWE_max percentile rank in its sample;
  carriers get orbital velocity x sqrt(1.26) and an added random velocity of 0.100 km/s per axis (E, N). Isotropic.
Predicted Delta for a hypothesis = mean over skies of (split_hyp - split_H0). Footing-specific hypotheses are fitted on their
own footing only. Combined prediction uses the data's inverse-variance weights.

## 6. Power
For each hypothesis, sample/combined and footing: the fraction of the 64 skies whose (split_hyp,k - mean split_H0) / sigma_data
reaches 2 and 3 in the predicted direction; also the normal-approximation value Phi(|pred|/sigma - k).

## 7. Words (per footing, on the combined statistic (a); per-sample words printed as information)
z = Delta_comb / sigma_comb; pred = BARE_f combined prediction; P2, P3 = BARE_f mock power at 2 and 3 sigma.
1. DIRECTION SIGNAL PRESENT: |z| >= 3 AND, in the null controls (union raw split), the Galactic-centre |split| exceeds that of
   at least 19 of the 20 random directions in both samples AND the 90-deg control has |z| < 2 in both samples.
2. else BARE-LAW SIZE DISFAVOURED: |Delta_comb - pred| / sigma_comb >= 3 AND P3 >= 0.5.
3. else NO POWER: P2 < 0.5.
4. else NO DIRECTION SIGNAL: |z| < 2.
5. else UNDECIDED.

## 8. Twins (must bite)
- TW1 planted direction: factor 1 + 0.20 mu3^2 on mock pairs whose true acceleration is below 10^0.5 a0_canonical; PASS per
  footing if the combined mean predicted Delta is negative (parallel boosted) with |mean| >= 5 SD/sqrt(64), and the mean
  Delta-slope (c) is positive.
- TW2 planted isotropic: factor 1.10 on the same pairs; PASS per footing if |combined mean Delta| < max(3 SD/sqrt(64), 0.01).
- TW3 frame defect: the gate re-run with the bearing from GALACTIC north must FAIL.
- TW4 mutated class: the gate re-run with the classes of 1 % of pairs flipped (seed 20261214) must FAIL.
- Second path: the union fit's Delta_U (one fit per class on all 20,527 pairs vs the H0 union mock split); PASS if
  |Delta_comb - Delta_U| <= sigma_comb.

## 9. Compute and outputs
`caffeinate -i nice -n 17 python3 -I -B`, at most 3 worker processes. Outputs in this folder only (compact .out / .json);
scratch arrays in the scratchpad, never committed. No network, no new data, repo-relative paths only.
