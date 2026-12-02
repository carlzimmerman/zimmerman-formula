# KAP1 FROZEN CRITERIA: a post hoc measurement of kappa from the Gaia DR4 Milky Way curve (SB1)

Committed alone on 2026-12-02, after the DR4 Milky Way RESULT (origin 731ad48284) and before any code of this lane exists
or any kappa value has been computed. Owner's words in chat: "Yes, run it" (to: "Should I run a post hoc kappa scan on
the DR4 Milky Way curve while the wide-binary chain runs?"). **A measurement made after the data, not a prediction.**
kappa = 1/2 FITTED (record: 0.551 +- 0.043, distance-free method); footings never pooled; not theory closed. Self-built
curve only; not independent of the theory's author. Nothing here says the data favour the framework.

## 1. Data
- The MWB1 measurement file SMF1 built from SB1's DR4 curve: `release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json`
  (headline). Beside it, information only: the post hoc diagnostic curve `diag_h_fit_lt_34p5/sb1_dr4_mwb1.json`.
- R rescaled by 8.122 / R0_used exactly as `mwb1_score.score_curve` does; bins outside CFG553's P2 grid dropped as it does.

## 2. Model
- Form B's RM-v curve exactly as CFG553 builds it (`cfg553_predict.Pred`, kind RMv: M_c = R (R nu_mono(g/a0) g)/G - M_b,
  kernel nu_mono = 1/(1 - exp(-sqrt y)), CFG532's machinery, no EFE), with a0 set by kappa:
  **a0(kappa, footing) = A0[footing] x kappa / 0.5** (canonical A0 = 9.36e-11, rho = rho_Lambda; alt A0 = 1.13e-10,
  rho = rho_total).
- Baryons: CFG553's five registered B1 census variants (stellar mass s = 1 -+ 0.105, 1 -+ 0.0525, 1). B2, B2b, B3 are
  printed as information.

## 3. Statistic
- chi2(kappa) per footing and per baryon variant, with MWB1's `chi2_min` covariance unchanged: diag(sigma_stat^2 +
  (0.02 M)^2) + (0.03 V)(0.03 V)^T (the 2 % model floor and the 3 % normalisation term of the measurement file).
- kappa grid 0.300 to 0.800, step 0.0025. Per variant: kappa_best, chi2_min, the Delta chi2 = 1 interval (68 %) and
  Delta chi2 = 4 (95 %). If the interval reaches a grid edge it is printed as open at that edge.
- **Headline per footing: the B1 envelope** = the union of the five variants' 68 % intervals (the baryon band dominates).
  Words: "kappa = 1/2 is inside / outside the B1 envelope" and the same for the record's 0.551. No other word.

## 4. Checks before the DR4 numbers are read
- **K1** at kappa = 1/2, the B1_s1 RM-v curve reproduces CFG553's sealed P2 V_c (cfg553_predictions.json) to 1e-6
  relative, both footings.
- **K2** a planted curve: CFG553's model at kappa = 0.60 on B1_s1 with the SB1 errors, no noise: recovered kappa_best
  within 0.005.
- **Twin 1** (`KAP1_MUTATE=1`): a0 scales as kappa^2 instead of kappa: K2 must fail.
- **Twin 2** (`KAP1_MUTATE=2`): the normalisation term dropped: the printed envelope must change (a bite check).
If K1 or K2 fails, or a twin does not bite, the word is NOT READY and no kappa interval is printed as a result.

## 5. Stated in advance
- kappa and the stellar mass are degenerate (more stars, less boost); the 3 % normalisation term and 2 % floor make the
  curve weak at the 10 % level of 0.50 vs 0.55. The expected outcome is an envelope containing both.
- The DR4 curve's frozen-script defect (h = infinity, ~1 km/s low) shifts kappa; the diagnostic curve shows by how much.
