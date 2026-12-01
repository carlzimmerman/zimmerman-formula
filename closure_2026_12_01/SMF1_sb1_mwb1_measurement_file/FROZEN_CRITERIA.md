# SMF1 frozen criteria: SB1's DR4 curve -> MWB1's measurement file (SB1 AMENDMENT_A2 section A2.8)

Written 2026-12-01, before any Gaia DR4 byte exists. Committed alone, before any script or number. Owner's words in chat,
2026-12-01: "Yes, write it" (to: "Should I write the A2.8 MWB1 file builder tonight too?").
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.

## 0. Why

A2.8 (deposited in DR4OC1 v1.1, DOI 10.5281/zenodo.24640777) fixes the measurement file MWB1 (and LFL1, which reads
MWB1's schema) scores for SB1. No code builds it. SMF1 writes that code and adds no rule.

## 1. What `smf1_build.py` writes, from `sb1_dr4.json` (written by `sb1_curve_a2.py --run dr4`)

- `id` "SB1 self-built (Gaia DR4)", `R0_kpc` 8.178, `gaia_release` "DR4", `ref` "SB1 (this record), AMENDMENT_A2",
  `published` the date of the run.
- `curve.R`, `curve.V`: SB1's bins (`R` = the bin's mean radius as SB1 writes it, `vc`) with R <= 27.5 kpc and V finite
  and > 0, in SB1's order. No bin beyond 27.5 kpc (SB1 counts for row P2 only).
- `curve.sigma_stat` per bin: sqrt( ((hi - lo) / 2)^2 + (f V)^2 ), hi / lo = SB1's 84th / 16th bootstrap percentiles,
  f = 0.03 for R <= 22 kpc, 0.15 beyond (the bin's mean R decides).
- `curve.norm_frac` 0.03, `curve.R_stretch_frac` 0.0; no `scalars`.
- Information keys MWB1 does not read: `sb1_info` with SB1's `slope_15_27p5`, `slope_err`, `slope_15_22`, `n_disc`,
  the sha256 of the input `sb1_dr4.json`, and the bins dropped.
- **Variant, no weight (A2.8):** the same file with `curve.sigma_stat` = (hi - lo) / 2 alone, `id` "SB1 self-built (Gaia
  DR4), random errors only (A2.8 variant, no weight)". Written to a second file, never passed in the same `--score` call
  as the scored file.
- `--run dr3 --input sb1_dr3.json` writes the same files with `gaia_release` "DR3" and "REHEARSAL, NON-SCORING" in the
  id; MWB1's and LFL1's `--score` refuse them by their own rule.

## 2. Tests before the data (Gaia DR3 only; none says anything about DR4)

- **K1 schema:** every key of MWB1's docstring schema present; R, V, sigma_stat equal lengths; R increasing, all
  R <= 27.5, V > 0, sigma_stat > 0; no scalars.
- **K2 recomputation:** sigma_stat recomputed independently from `sb1_dr3.json` agrees to 1e-12 relative; the kept bin
  count equals the count of SB1 bins with R <= 27.5 and V > 0.
- **K3 MWB1 path:** `score_analysis` from `mwb1_score.py` (imported read-only, sha256 pinned
  661cc415916148558b59ecbcf371cb5e79f9b86228614ce4702bef7ee962f6dd) runs on the DR3 rehearsal file and returns a label
  for every P2 row on both footings. The labels are printed, NON-SCORING (the DR3 numbers were known before this lane).
- **K4 LFL1 path:** `lfl1_score.py`'s `score` (imported read-only) runs on the same file on both footings; labels
  printed, NON-SCORING.
- **K5 refusal:** `mwb1_score.py --score` on the DR3 rehearsal file exits non-zero with its REFUSED line.
- **Twins:** `SMF1_MUTATE=1` keeps bins to 30 kpc (K1 must fail); `SMF1_MUTATE=2` uses 3 % beyond 22 kpc (K2 must fail).

Word: `SMF1 READY` if K1-K5 pass and both twins bite; otherwise `SMF1 NOT READY: <which>`. Labels printed in K3 / K4 add
no word and are not results.

## 3. Not done here
No DR4 run, no score, no deposit. It edits no file of SB1, MWB1, LFL1 or the pre-registration.
