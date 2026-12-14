# QW19_COMBINED_RESIDUAL — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after the
commit; changes go in DEPARTURES.md.

## Why this lane

QW18_RESIDUAL_FEATURES (criteria 4b5c649905, result 71dbdeb102) returned NO-FEATURE / NO-FEATURE. Its
printed-not-graded diagnostic (D6) found that the half-A-trained multi-feature models still predict half B
(Lasso R^2 0.109, boosting 0.131). Two measurement effects can produce that structure without any physics:
- the N-dependent bias of the clipped gapper estimator;
- richness and redshift-assignment systematics.

This lane grades the **combined** model after removing both. A positive word is a **pointer** to the
environment-carried second argument. It adopts nothing and changes no gate word.

## Inputs (frozen)

- Sample, residual r, features F1-F13, the HEALPix nside-8 A/B split and both footings: exactly as built by
  QW18's `qw18.py` at commit 71dbdeb102. That means its definitions and measurement section, up to
  `# ---- per footing`, executed read-only, with no change.
- Footings canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, never pooled.

## Step 1 — estimator-bias mocks

- For each group, take N0, its number of velocity members before clipping, and its measured sigma_obs.
- Draw 50 mock velocity sets from a Gaussian of SD sigma_obs and size N0 (seed 19).
- Pass each set through the **identical** pipeline: three 3-sigma gapper clipping passes, the N >= 5 rule,
  then the gapper.
- Mocks that fall below 5 members are skipped. If more than 10 of a group's 50 mocks are skipped, the
  group is dropped (counted).
- bias_g = mean over mocks of log10 sigma_mock - log10 sigma_obs. Corrected residual: r_c = r - bias_g.

## Step 2 — nuisance removal (fit on A only)

- OLS on A: r_c ~ 1 + F1 + F1^2 + F2 + F3 + F13. Apply A's coefficients to both halves: r'' = r_c - fit.
- **Nuisance features** (never in the physics model): F1, F2, F3, F13.
- **Physics features** (9): F4 quiescent fraction, F5 mean g-r, F6 central dominance, F7 magnitude gap,
  F8 z, F9 log R_rms, F10 local density, F11 log distance to a larger group, F12 |v_central| / sigma.
  Each is standardised with half A's mean and SD.

## Step 3 — models trained on A only

- **Primary (graded):** Lasso on the 9 physics features. Alpha by the 1-SE rule over 5-fold CV grouped by
  HEALPix pixel, using a 100-alpha path with eps 1e-3.
- **Secondary (printed, not graded):** HistGradientBoostingRegressor with max_depth 3, max_iter 300,
  learning_rate 0.05 and random_state 19.

## Step 4 — grade on B (primary model; A's fitted predictor applied unchanged)

- rho_B = Pearson correlation between the A-trained prediction and r''_B.
- SE = HEALPix-pixel delete-one jackknife SE of rho_B. z = rho_B / SE (one-sided, positive).
- R^2_B = 1 - SSE/SST of the prediction on r''_B. No refit on B.
- **Stable features:** fit a Lasso on B alone with A's alpha. A physics feature is stable if its A and B
  coefficients are both non-zero, share a sign, and both have |coef| >= 0.01 dex per SD.

## Words (per footing)

- **NO-DATA**: fewer than 1,000 groups in A or B after the mock-drop rule.
- **COMBINED-FOUND**: z >= 5 and R^2_B >= 0.03, with at least one stable feature.
- **COMBINED-WEAK**: either 3 <= z < 5, or z >= 5 with R^2_B < 0.03 or no stable feature.
- **COMBINED-NONE**: anything else, including a primary Lasso that selects no physics feature.
- **Lane word**: COMBINED-FOUND only if both footings return it with at least one shared stable feature.

## Controls (failure -> lane word NO VERDICT)

- **K1 null**: permute r''_B within B 200 times (seed 19), keeping A's predictor fixed. z >= 5 must occur
  0/200 times, and z >= 3 at most 10/200 times.
- **K2 injection** (twin files): add 0.05 dex x standardised F6 to r on both halves before step 1. The
  pipeline must return COMBINED-FOUND on both footings, with F6 among the stable features.
- **T1 checker twin**: a physics-feature list that contains a nuisance feature (F2) must make the checker
  exit non-zero.
- **K4 printed, not graded**: the slope of r_c against F2 on B, before step 2, with its jackknife z. This
  shows whether the mocks alone removed the richness trend.

## Expectation stated before running

QW18's transfer of R^2 about 0.11 shrinks once the bias and richness are removed. Expected word:
COMBINED-WEAK or COMBINED-NONE. A COMBINED-FOUND would have to be carried by F4, F6, F7 or F9.

## Scope

CPU only, nice -n 17. Outputs: qw19.py, qw19_check.py, qw19_results.json/.out, the twin outputs
qw19_k2_injection.json/.out, REPORT.md and DEPARTURES.md.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
