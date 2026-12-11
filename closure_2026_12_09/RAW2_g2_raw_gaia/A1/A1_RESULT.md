# RAW2 A1 result: the pre-registered per-object DR4 analysis, re-run exactly as frozen: UNDECIDED / UNDECIDED

2026-12-11. Criteria `A1_CRITERIA.md` (local 1424295cef, committed alone first). Information only: adopts nothing,
changes no gate word. The pre-registration was not edited (sha256 20677265fdac... unchanged). kappa = 1/2 and 5.41
FITTED. Footings never pooled. No network; nothing was missing.

## Words (the frozen outcome map's own labels)

| | canonical | alt |
|---|---|---|
| gamma-hat, sigma_fit, sigma_b | 1.1375, 0.0475, 0.0629 | 1.1575, 0.0487, 0.0572 |
| (gamma - 1)/sigma_b ; (anchor - gamma)/sigma_b | +2.19 ; +0.38 | +2.75 ; +0.60 |
| robustness (a) / (e) / (g2) | UNDECIDED / UNDECIDED / UNDECIDED | UNDECIDED / SCREENED_EXCLUDED / UNDECIDED |
| **A1 verdict (frozen label)** | **UNDECIDED** | **UNDECIDED** |
| KMS1 beside (information) | predicts 1.0000 for every pair: +2.19 sigma_b from gamma-hat, same as Newton | 1.0000: +2.75 sigma_b |

G2 stays FAILS and G15 stays CANNOT BE DECIDED: a rerun of the registered DR4 chain is not D15.

## Checks

- **A1-K0:** pre-registration 20677265..., pipeline 7c884e0e..., outcome map f5df0243..., catalogue 43badf73...,
  sigma_sys fcf81c89..., R file 62350272... all as frozen.
- **A1-P, per object from raw rows:** all 7,416 pairs found in the raw extract (sha256 2bc0ea72...); the frozen
  builder's formulas give sep_kAU, v_perp, M1, M2, d with **0.0 relative difference** from the catalogue in every
  column; every pair passes the frozen cuts recomputed on raw columns. **REPRODUCED.**
- **A1-F, the frozen fit:** `pipeline_A1.out` (the fit log; `.log` files are git-ignored here) equals release day's `pipeline_dr4.log` line for line except the
  echoed catalogue path (4 diff lines). 34 s, peak RSS 4.2 GB.
- **A1-O:** `outcome_map_A1.out` is identical to release day's `outcome_map_dr4.out` apart from its title tag.
- Not re-run (stated in the criteria): the builder's chance-alignment KDE rebuild, which would overwrite release-day
  caches in the shared extract folder; its byte-identity was certified on release day.

## KMS1 motion screen beside (information only)

Per pair speed relative to the Galaxy's non-rotating frame (pair-mean RV for 7,133 pairs, perpendicular lower bound
for 283): minimum 14.0 km/s, 1st percentile 141.5, median 230.5, 95th 261.3 km/s; no pair below 5 km/s. Screen
S = 1/(1 + (v/v*)^2): reading TD (v* median 0.16 / 0.19 km/s) S at most 1.7e-4 / 2.3e-4, mean 1.6e-6 / 2.1e-6;
TC and TH at most 3e-16 and 1e-14. KMS1's predicted pooled gamma is 1.0000 on both footings, so on this sample it
cannot be told from Newton (or from form B), and it sits as far from DR4's gamma-hat as Newton does.

## Reading beside RAW2

The pre-registered chain reads 1.1375 / 1.1575, UNDECIDED. RAW2's own pipeline reads 1.068 / 1.076 on its own
selection, and 1.019 / 1.038 on these same 7,415 pairs (RAW2 F14): the difference between them is the estimator, not
the per-object inputs, which reproduce to the last digit.

## Files and hashes

`A1_CRITERIA.md`; `a1_perobject.py` -> `a1_perobject.out`, `a1_perobject.json` (49c586f9...); `pipeline_A1.out`
(5f8d0349...), `pipeline_A1.time`; `outcome_map_A1.out` (04270723...), `outcome_map_A1.json` (1c0f802e...).
