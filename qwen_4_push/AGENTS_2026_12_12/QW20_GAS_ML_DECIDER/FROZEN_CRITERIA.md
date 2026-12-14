# QW20_GAS_ML_DECIDER — FROZEN CRITERIA

Committed alone, before any script, harness or graded number exists in this folder. Never edited after
the commit; changes go in DEPARTURES.md.

## Why

QW19_COMBINED_RESIDUAL (daae532928) returned COMBINED-FOUND. At fixed stellar mass, groups with a higher
quiescent fraction (F4) have larger velocity dispersions than form B predicts from their stars. The fitted
term is +0.032 dex per SD; alone, F4 gives z +17.9 on half B. Two baryon-accounting explanations are
untested:
- (1) hot gas, which QW19 does not count;
- (2) a heavier stellar mass-to-light ratio in old populations.

This lane decides between "accounting" and "a lead for the environment-carried second argument". It
adopts nothing and changes no gate word.

## Inputs (frozen)

- QW19's sample, bias-corrected residual r_c, features and nuisance set, built by executing `qw19.py`
  (commit daae532928) read-only up to `results = {}`. Both footings, never pooled.
- eRASS1 primary cluster and group catalogue v3.2 (Bulbul et al. 2024):
  `_external_data/erass1_clusters_bulbul2024/erass1cl_primary_v3.2.fits`, sha256
  e79c392e2d7b9e26105ead7d56787713465aa853feb040a227891fb9571b9a54, verified first.
- Scout, counts only, taken before this file: 264 DESI groups have an eRASS1 system within 500 kpc
  projected with |dz| <= 0.01. No residual or slope was computed on them.

## Part 1 — hot gas (matched sample)

- **Match.** An eRASS1 system lies within 500 kpc projected (at the DESI z_grp) and |BEST_Z - z_grp| <= 0.01.
  The nearest such system is used, and each eRASS1 system matches at most one group (the nearest).
- **Gas.** M_gas = MGAS500 x 1e11 Msun, as catalogued. Its R500 aperture comes from a calibrated mass
  scaling; that is recorded as a declared model dependence, not corrected.
- **Two residuals per matched group.**
  - r_* is QW19's r_c (stars only).
  - r_g has the same construction with M_b -> M_b + M_gas, using the same deep-regime virial relation
    and the same mock bias.
  - Regime cut recomputed with M_b + M_gas: G (M_b + M_gas) / R_rms^2 < 0.5 a0.
- **Nuisance.** For each residual separately, OLS on the matched sample:
  r ~ 1 + F1 + F1^2 + F2 + F3 + F13 + F4z. F1 is log10 of that residual's own baryonic mass. F4z is F4
  standardised with QW19's half-A mean and SD. The graded number is the F4z coefficient, s_* for r_* and
  s_g for r_g.
- **Uncertainty.** A paired bootstrap over matched groups (2,000 resamples, seed 20) gives SE(s_*),
  SE(s_g) and SE(s_* - s_g). z_g = s_g / SE(s_g).
- **Words (per footing):**
  - NO-DATA: fewer than 100 matched groups after the regime cut.
  - **GAS-ABSORBS**: |z_g| < 2 and (s_* - s_g) / SE(s_* - s_g) >= 2.
  - **GAS-DOES-NOT-ABSORB**: z_g >= 3, positive (the sign QW19 found).
  - **GAS-UNDECIDED**: otherwise.
  - s_* is printed, along with whether it is positive in the matched sample.

## Part 2 — old-population mass-to-light (all QW19 groups)

- Replace each group's stellar mass by M_b(f) = M_b x (1 + (f - 1) x F4). The quiescent share of stars is
  heavier by the factor f; f = 1 is the catalogue.
- Recompute the stars-only residual and F1 with M_b(f), keeping the mock bias unchanged. Then run OLS on
  all groups (both halves; no grading split is needed for a root):
  r ~ 1 + F1 + F1^2 + F2 + F3 + F13 + F4z.
- f* = the smallest f in [1, 10] at which the F4z coefficient reaches 0, by bisection to 1e-4. If none
  exists, f* > 10.
- **Words:**
  - **ML-CAN-ABSORB**: f* <= 1.8, within a Chabrier-to-Salpeter-like range.
  - **ML-MARGINAL**: 1.8 < f* <= 2.5. The record's SNL1 asks 2.1x Chabrier on SLACS, but 1.2x Kroupa on SNELLS.
  - **ML-CANNOT**: f* > 2.5.

## Lane word (per footing)

- **SECOND-ARGUMENT-LEAD**: GAS-DOES-NOT-ABSORB and ML-CANNOT.
- **ACCOUNTING**: GAS-ABSORBS or ML-CAN-ABSORB.
- **OPEN**: anything else, with the two part words printed.

## Controls (failure -> NO VERDICT)

- **K1 gas shuffle:** permute M_gas among matched groups 200 times (seed 20) and rerun Part 1's point
  estimates. GAS-ABSORBS may occur at most 10/200 times.
- **K2 M/L root sanity (twin outputs):** subtract the fitted F4z term from r_c (f = 1) and rerun Part 2.
  The result must be f* <= 1.05.
- **T1 checker twin:** a results file whose Part 1 word disagrees with its own printed numbers must make
  the checker exit non-zero.

## Expectation stated before running

With about 264 matched groups, Part 1 has limited power: QW19's F4 effect would scale to z about 3-4.
Expected Part 1 word: GAS-UNDECIDED.

For Part 2: a +0.032 dex per SD term in sigma is about +0.13 dex per SD in mass, so f* is probably
2-4 (ML-MARGINAL or ML-CANNOT).

Expected lane word: OPEN.

## Scope

CPU only, nice -n 17. Outputs: qw20.py, qw20_check.py, qw20_results.json/.out, twin outputs
qw20_k2_twin.json/.out, REPORT.md and DEPARTURES.md.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
