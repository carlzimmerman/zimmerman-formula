# DFJ1 RESULT: per-tracer likelihood for DF2 and DF4 (row 36), form B against Newton

2026-11-19. TEST lane under `FROZEN_CRITERIA.md` with amendment A1. Adopts nothing, relabels no lane, changes no
scorecard word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a
particle. Footings canonical / alt, never pooled. Run: `OMP_NUM_THREADS=1 python3 -I dfj1.py` (about 10 min) ->
`dfj1.out`, `dfj1.json`. Data: arXiv sources in `_external_data/dfj1/` (151 MB).

## As frozen, then under A1

As frozen the lane **STOPPED AT KA** (`dfj1_KA_asfrozen.out`). Two clauses failed. KA4: the ML error-inflation factor
was biased about 13 % low at this sample size. KA5 (DF2 only): a planted 50 km/s object moved ln LR by +2.36 against
a line of 2. Amendment A1 was written after a diagnostic and before any real-data likelihood. It debiases s by a frozen
0.867 (re-checked on a fresh seed) and reports KA5's interloper clause instead of gating on it. Under A1 KA1 to KA5
pass (`dfj1_KA.out`). Mutations M1 (law to Newton), M2 (projection factor 2 dropped) and M3 (inflation applied twice)
each bite (`dfj1_MUTATE_M*.out`). Instrument reconciliation from repeat measurements only: delta_Keck +13.0 km/s
(Emsellem +12.5), delta_FLAMES +5.0, s 0.80 (used 1.0).

## Words

| galaxy | footing | LR (B/N, marginal) | p_B | word |
|---|---|---|---|---|
| DF2 | canonical | 4.8e-12 | < 2.5e-4 (0 of 4000; asymptotic 4e-16) | **FORM B EXCLUDED, FRAGILE** |
| DF2 | alt | 1.1e-13 | < 2.5e-4 (asymptotic 3e-18) | **FORM B EXCLUDED, FRAGILE** |
| DF4 | canonical | 2.5e-7 | < 2.5e-4 (asymptotic 1e-9) | **FORM B EXCLUDED, FRAGILE** |
| DF4 | alt | 3.9e-8 | < 2.5e-4 (asymptotic 1e-10) | **FORM B EXCLUDED, FRAGILE** |

The word holds at every bracket edge for outlier prior and model, measurement-failure rate, anisotropy, cluster
profile, distance (+-1 sigma), Upsilon_V (1.2 to 2.5) and error inflation. The weakest of these edges is Upsilon_V 1.2:
LR 1.5e-6 (DF2) and 4.5e-5 (DF4). The word changes only with the **tracer set**:
- DF2 clusters only: S1 (van Dokkum 2018 + erratum, 10 Keck clusters): LR 0.020, p 0.009, DISFAVOURED. S4 (all 16
  clusters, every instrument): LR 0.059, p < 0.001, DISFAVOURED. S3 (Fahrion 2025's own 16): LR 0.25, p 0.013, NO
  VERDICT. Any set that includes the integrated stars is EXCLUDED: S5 and S6 (stars only), and S7 (Emsellem 2019, LR
  1.2e-3).
- DF4: S1 (7 clusters only): LR 0.021, p 0.004, DISFAVOURED. S2 (KCWI stars only): EXCLUDED.

## What drives it

The integrated stellar dispersions decide the word. Form B's Jeans solution for the cored Sersic bodies (n 0.6 / 0.79)
predicts an aperture sigma of 23.1 km/s for DF2's KCWI field (measured 8.5 +2.3 -3.1) and 19.8 km/s for DF4's (measured
8.0 +2.3 -1.9). Newton predicts 8.4 and 7.6. A drop-one jackknife changes ln LR by +17.0 for DF2's KCWI, +4.5 for DF2's
MUSE stars and +11.3 for DF4's KCWI. Every other single tracer changes it by less than 1.5. **GC101 no longer decides
DF2** (drop-one change +0.27). Its FLAMES velocity (1836) and its Keck velocity (1800, which is 1787 in the MUSE frame)
disagree by about 3.4 sigma, and the measurement mixture reconciles them. The likelihood itself shows a "one cluster"
fragility only when cluster sets are used alone, and Fahrion's single-instrument set is the one that reads NO VERDICT.

Caveat: the stellar terms are split-normal approximations to published summaries, read 4 to 5 sigma into their tails.
DF2's KCWI posterior extends to 0 with a 95 % upper limit of 11.8 (Danieli 2019); a heavier true tail would weaken the
LR, but would not reach the clusters-only level unless the stars are dropped.

## Reported, not graded

- Constant-a0 MOND (a0 1.2e-10), ln LR against Newton. DF2: EFE at d_proj -5.5, at 1.5 d_proj -9.7, isolated -31.1.
  DF4: -8.7, -10.9, -17.7. MOND with an EFE is also disfavoured against Newton, but much less than form B.
- Distances. DF2 at 13 Mpc: LR 3.8e-4. DF2 at 16.2 Mpc: 1.2e-7. DF4 at 13.5 Mpc: 1.1e-4. All EXCLUDED.
- van Dokkum's superseded GC-98 velocity (S2): DISFAVOURED. Newton fits well: p_N is 1.0 for DF2 and 0.43 for DF4.

## Limits

Spherical, constant-beta Jeans models. No flattening: DF2's b/a is 0.85. Prolate rotation enters only through a mean
term borrowed from the second moment. The interloper density at DF2's velocity is set by the frozen group-Gaussian
prior (the KA5 shift of +2.36 is reported). Form B's tidal cut uses the projected host distance, which gives the
strongest tide the data allow. Nothing was taken from the scorecard or changed in it.
