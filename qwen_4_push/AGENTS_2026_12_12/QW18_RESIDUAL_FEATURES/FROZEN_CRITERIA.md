# QW18_RESIDUAL_FEATURES — FROZEN CRITERIA

Committed alone, before any script, harness, fixture or number exists in this folder. Never edited
after the commit; every change goes in DEPARTURES.md with its reason.

## Question

The record's latest constraint (EXTERNAL_ASSESSMENT_2026_12_14) says a fix for the mass-deficit
gates must carry a **second argument set by the environment**, not a global scale. The blind formula
search (QW_MONKEY_LAB) found no robust candidate. This lane borrows the interpretability approach
(train a model on the law's residuals, then read off which inputs it uses) and asks one question:

> Does any catalogue-observable environment feature, chosen blind on one half of the sky,
> explain form B's per-group velocity-dispersion residual on the other half?

A positive answer is a **pointer only**. It adopts nothing and changes no gate word. A law change
must be derived in its own lane and re-graded on all 17 gates.

## Data (on disk, outside version control, read-only)

- DESI DR1 BGS group catalogue v1.0: `_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits`,
  sha256 fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b. The script verifies the hash
  first and stops on a mismatch.
- Scout count (taken before this file, from the catalogue alone): 15,910 groups with >= 5 members at
  Z_ASSIGNED_FLAG == 0. No residual, dispersion or law value was computed before this commit.

## Selection (frozen)

1. Members: all rows sharing IGRP. **Velocity members** are rows with Z_ASSIGNED_FLAG == 0 only;
   **mass members** are all rows of the group, whatever the flag.
2. Keep groups with N_spec >= 5 velocity members.
3. z_grp = median z of velocity members; keep 0.02 <= z_grp <= 0.25.
4. v_i = c (z_i - z_grp) / (1 + z_grp). Interlopers: three passes of clipping at |v_i| > 3 sigma_gap
   (sigma_gap = the gapper estimator of the current members); re-apply the N_spec >= 5 cut after clipping.
5. sigma_obs = gapper estimator of the surviving velocities. Keep 50 <= sigma_obs <= 1500 km/s. The
   catalogue carries no per-galaxy redshift error, so none is subtracted.
6. Distances use a measuring convention: flat, Omega_m = 0.3, H0 = 70 km/s/Mpc (z <= 0.25; printed).
   R_rms = projected rms radius of velocity members about their LOGMSTAR-weighted centre, physical kpc.

## The law's prediction and the residual (per footing, never pooled)

- M_b = sum over mass members of WEIGHT x 10^LOGMSTAR (stars only, as catalogued). Gas is not added:
  missing hot gas is part of what the residual measures, not something this lane corrects.
- sigma_law from form B's deep-regime virial relation, sigma_los^4 = (4/81) G M_b a0.
- Regime cut: keep groups with G M_b / R_rms^2 < 0.5 a0 (each footing applies its own a0).
- Residual: r = log10 sigma_obs - log10 sigma_law.
- Footings: canonical a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2.

## Features (frozen list; catalogue-observable only)

F1 log10 M_b (the baseline) · F2 N_spec · F3 log10 N_all (all members) · F4 WEIGHT-weighted quiescent
fraction (QUIESCENT) · F5 mean G_R · F6 central dominance M*_central / M_b (central = the IS_SAT == 0
member; if none, the most massive) · F7 magnitude gap (2nd minus 1st brightest ABS_MAG_R) · F8 z_grp ·
F9 log10 R_rms · F10 local density = number of other groups (N_all >= 3) within 2 Mpc projected and
|dv| < 1000 km/s · F11 log10 distance to the nearest group with larger L_TOT within 2000 km/s (capped at
20 Mpc) · F12 |v_central| / sigma_obs (dynamical-state proxy) · F13 fraction of mass members with
Z_ASSIGNED_FLAG != 0 (a systematics feature).

**Forbidden as features:** M_HALO, P_SAT, VMAX, or anything derived from them. They come from a halo
model, not from the data. The checker refuses any run that reads them into the feature matrix.

## Split (frozen)

HEALPix nside 8, RING ordering, of each group's z_grp-member median (RA, DEC): even pixel index -> half
A (discovery), odd -> half B (confirmation). Half B is not read for anything until step 4 below.

## Procedure

1. On A only: fit the baseline r = b0 + b1 F1 + b2 F1^2 (OLS). r' = r - baseline.
2. On A only, standardise F2-F13 with A's means and SDs.
   - (i) Lasso on r' with 5-fold CV grouped by HEALPix pixel, lambda by the 1-SE rule.
   - (ii) sklearn HistGradientBoostingRegressor (max_depth 3, max_iter 300, learning_rate 0.05,
     random_state 18), with permutation importance on the held-out CV folds (10 repeats, seed 18).
3. **Candidate** = the feature with the highest permutation importance among those with a non-zero
   Lasso coefficient. Its sign is the sign of its Lasso coefficient. If Lasso selects none, the word
   is NO-FEATURE and half B is never opened.
4. On B: apply A's baseline coefficients and A's standardisation, then regress r'_B on the candidate
   alone. z_B = slope / SE, with SE = the larger of the HC3 robust SE and the HEALPix-pixel block
   jackknife SE. Delta R^2_B = R^2 of that single-feature fit.

## Words (per footing)

- **NO-DATA**: fewer than 1,000 groups in A or in B after all cuts.
- **SYSTEMATIC**: the candidate is F13, or adding F13 as a covariate in the step-4 fit drops z_B below 3.
- **FEATURE-FOUND**: the sign on B matches A, one-sided z_B >= 5, and Delta R^2_B >= 0.05.
- **WEAK-HINT**: the sign matches and either 3 <= z_B < 5, or z_B >= 5 with Delta R^2_B < 0.05.
- **NO-FEATURE**: anything else.
- Tag [RICHNESS] if the candidate is F2 or F3 (richness tracks dispersion noise).
- **Lane word**: FEATURE-FOUND only if both footings return FEATURE-FOUND on the same feature.
  Otherwise the per-footing words are printed side by side; nothing is pooled.

## Controls and twins (run before the real word is read; any failure -> lane word NO VERDICT)

- **K1 null**: permute r'_B within half B 200 times (seed 18), keeping the A-chosen candidate. Must
  give 0/200 FEATURE-FOUND and <= 10/200 WEAK-HINT.
- **K2 injection** (twin outputs, separate files): add 0.10 dex x standardised F4 to r on both halves.
  The full pipeline must select F4 and return FEATURE-FOUND on both footings (power check).
- **T1 checker twin**: a feature list containing M_HALO must make the checker exit non-zero.
- **K3 printed, not graded**: the mean of r on B and its slope against F1, per footing.

## Expectation stated before running

Per-group dispersions from >= 5 members are noisy (fractional error about 1/sqrt(2N), so ~0.1 dex at
N = 10). Expected word: WEAK-HINT or NO-FEATURE. The likeliest candidates are the dynamical-state
features F6, F12 and F7.

## Scope

- Image models on Legacy Survey cutouts are out of scope. A stage-2 image lane needs its own frozen
  criteria, and is allowed only if this lane returns FEATURE-FOUND or WEAK-HINT.
- Compute: CPU only, nice -n 17, under 2 GB RAM. Outputs: qw18.py, qw18_check.py, per-footing
  .json/.out, twin outputs under separate names, REPORT.md, DEPARTURES.md.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
