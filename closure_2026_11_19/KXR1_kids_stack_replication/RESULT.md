# KXR1: test 2 (internal) NO VERDICT, test 1 (eRASS team's KiDS profile) NO VERDICT. Like for like, the team's own KiDS profile AGREES with the record's pipeline. The flat outer shape is not made by the pipeline, but its 2.7 sigma tension with form B does not survive defensible variants

The flat 2-3 Mpc shape is not an artefact of the record's stacking code:
- the code reproduces the record exactly (KA1, and KA2 at |d| 0);
- the null tests pass;
- the eRASS1 team's own KiDS-1000 stacks of the same clusters show the same slope as the record's pipeline on those clusters.

What does not hold is the significance of the slope against form B. It is +2.7 sigma at baseline with honest covariance. Three things that should not matter bring it to +1.0 to +1.8 sigma:
- a fresh random-point realisation;
- the stricter source cut;
- per-cluster equal weights.

So row 20's shape failure rests on a slope near the 2-sigma line. That slope is sensitive to the random-point realisation, which is the same order as its statistical error.

Criteria: `FROZEN_CRITERIA.md` (sha256 in `FROZEN_SHA256.txt`, frozen before any number). Amendments: `AMENDMENTS.md` A1-A3.
- A1 changes the definition of the KA1 level, with the stack written in the boost-applied form. It was written after the first run had printed. Every word in this file is the same in the first run's form, which is kept in `kxr1_internal_run1_rt20form.out`.
- A2 and A3 were written before any test-1 number was computed.

The lane is not blind. kappa = 1/2 and X are FITTED. Cold dark energy, never a particle. Not theory closed. Row 20 and the scorecard are not edited. Nothing here says the data favour the framework over LCDM. Not committed.

## Test 2: the record's stack (M3, 109 clusters, h 0.672 headline)
Form B's slope is the same number for both footings, canonical a0 9.3603e-11 and alt 1.132e-10. In the record's "fs" mode the cluster prediction does not take the footing. The two f* cells give -1.343 and -1.340.

| check | s_d (bin 6 to bin 7) | sigma | Z_B vs form B (f* 0.034 / 0.0615) |
|---|---|---|---|
| record, diagonal errors | -0.388 | 0.316 (record 0.33) | +3.03 / +3.02 |
| cluster bootstrap / cluster jackknife | -0.388 | 0.334 / 0.351 | +2.87 / +2.71 |
| sky-patch jackknife K 12 / 20 / 30 | -0.388 | 0.352 / 0.311 / 0.289 | |
| **honest (max), C1: HONEST (0.352 <= 0.41)** | **-0.388** | **0.352** | **+2.71 / +2.70** |
| h 0.686 | -0.331 | 0.355 | +2.87 / +2.86 |
| extended randoms (M3A1, 20 per cluster) | -0.493 | 0.297 | +2.86 / +2.85 |
| no random subtraction | -0.471 | 0.308 | +2.83 |
| no PSF-leakage term / B = 1 | -0.388 / -0.399 | 0.35 | +2.71 / +2.68 |
| **equal weights per cluster** | -0.665 | 0.450 | **+1.51** |
| **re-measured, own 10 randoms per cluster (same Draw, KA2 exact)** | -0.683 | 0.362 | **+1.82** |
| **re-measured, Z_B > z_l + 0.4** (own randoms) | -0.843 | 0.475 | **+1.05** (1.05 sigma from form B) |
| re-measured, detection centre (RA, DEC) instead of RA_XFIT | -0.674 | 0.364 | +1.84 |

Covariance: corr(bin 6, bin 7) is +0.22 by bootstrap and +0.30 by patch jackknife. The off-diagonal term does not inflate the slope error; cluster-to-cluster scatter raises it only from 0.32 to 0.35.

**Nulls (N1), all PASS, patch-jackknife errors:**
- Cross shear: bin 6 +0.2 +- 5.2, bin 7 +3.3 +- 3.7. Slope effect +3.2 +- 4.4, against half the tangential excess, 5.6 M_sun/pc^2.
- Random-minus-random: +4.7 +- 4.5 and -2.3 +- 2.4. Slope effect -5.2 +- 3.4.

**Splits (each half's own jackknife or bootstrap):**

| split | half A: s_d | Z_B | half B: s_d | Z_B | half-vs-half Z |
|---|---|---|---|---|---|
| redshift | z low: -0.09 +- 0.46 | +2.71 | z high: -0.87 +- 0.60 (weight 0.27) | +0.79 | +1.02 |
| sky | KiDS-N: +0.21 +- 0.47 | +3.31 | KiDS-S: -0.90 +- 0.51 | +0.88 | +1.59 |
| MGAS500 | gas low: -0.08 +- 0.54 | +2.37 | gas high: -0.70 +- 0.53 | +1.21 | +0.83 |

No pair differs at 2.5 sigma. The flat shape is carried by low z, KiDS-N and the lighter half. That agrees with M3A1.

**Word W2: NO VERDICT** as frozen.
- REPLICATES fails because variants drop below Z_B 2: equal weights, the fresh randoms and the z_l + 0.4 cut.
- DOES NOT REPLICATE is missed narrowly. The z_l + 0.4 cut is 1.05 sigma from form B against the 1.0 line. The fresh-randoms run, which carries no extra choice, is 1.8 sigma.

Reading: the slope is pipeline-stable in code but realisation-unstable in the random term. With the cluster-centred signal held identical (KA2 |d| 0), three random sets give three bin-7 values:

| random set | bin 7, M_sun/pc^2 | s_d |
|---|---|---|
| F1's 5-6 per cluster | 37.35 | -0.39 |
| M3A1's 20 per cluster | 35.57 | -0.49 |
| this lane's 10 per cluster | 34.08 | -0.68 |

The spread is about one bin-7 sigma (2.8).

## Test 1: the eRASS1 team's KiDS-1000 profile (Kleinebreil et al. 2025, A&A 695, A216, arXiv 2402.08456)
The data are digitised from the vector PDFs. Axis calibration residuals are below 2e-8. Theta / R is constant to 0.4-1.8 % on the paper's linear 0.25 Mpc bins (A3).

What the paper shows:
- stacked reduced shear g_t for all eRASS1 clusters in KiDS (237), in three KiDS tomographic bins x three z bins, from 0.875 to 2.375 Mpc;
- no mass-split profile, so M3's mass range is not available.

No later eRASS1 x KiDS profile was found.

| | slope 1.625 to 2.375 Mpc | Z vs record M3 (-0.39) | Z vs form B (-1.34) | word |
|---|---|---|---|---|
| team, z 0.1-0.3 | -0.50 +- 1.06 | -0.10 | +0.80 | NO VERDICT |
| team, z 0.3-0.5 | -0.45 +- 0.93 | -0.07 | +0.96 | NO VERDICT |
| **team, joint z 0.1-0.5 (graded)** | **-0.47 +- 0.69** | -0.11 | +1.27 | **NO VERDICT (no power)** |
| team, power law over 4 points beyond 1.4 Mpc (reported) | -0.54 [-1.13, +0.05] | | | |
| team, A2's literal radii (bracket) | -0.94 [-1.51, -0.38] | | | NO VERDICT |

**Like for like (A2): the record's pipeline on the same clusters against the team's slope**

| sample | record's slope | Z | word |
|---|---|---|---|
| z 0.1-0.3 | -0.24 +- 0.52 | -0.22 | AGREES |
| z 0.3-0.5 | -0.72 +- 0.59 | +0.24 | AGREES |
| z 0.1-0.5 | -0.39 +- 0.40 | -0.11 | AGREES |

The team's own KiDS stack is as shallow as the record's. It is not steeper.

**Survey-difference figures (reported, not graded): (survey - KiDS) / survey on the same clusters, R >= 1.6 Mpc/h**
- HSC: +0.25 +- 0.15. KiDS-N sits lower than HSC there, not higher.
- DES: -0.08 +- 0.12.

So there is no KiDS-only outer excess on common clusters. The figure averages over all radii-weighted clusters, not M3.

## Checks
- KA1 PASS (after A1):
  - d6 43.19 (record 43.2) and d7 37.35 (37.4);
  - s_d -0.388 (-0.39);
  - pred7 / d7 0.577 (0.578);
  - p6 35.66 against the record's rounded 35.9 (0.7 %);
  - s_B -1.343 (-1.34);
  - diagonal sigma 0.316 (0.33; 0.324 in RT20's form).
- KA2 PASS: my F1-estimator ESD on the rebuilt KiDS cache equals X7's Draw for all 109 M3 clusters, max |d| 0.0. E is identical as well.
- MUTATE:
  - MU1 bins swapped: s_d -0.39 -> +0.39. BITES.
  - MU2 e2 flipped: KA2 FAILS (|d| 1.3e3). BITES.
  - MU3 form-B shape injected: Z_B -0.00. PASS.
  - Test-1 mutate (radii reversed): slope -0.47 -> +0.29, word changes. BITES.

## Limits
1. One shear survey and one cluster list. This lane tests the pipeline, not whether KiDS itself carries an outer systematic.
2. Form B's slope for each half and for the team's all-cluster sample is not recomputed. The full-M3 s_B is used throughout. Form B enters only through M3A1's stored per-bin pred / A.
3. Optical (BCG) centre: NOT EVALUABLE. The CDS service for the eRASS1 optical catalogue returned an unavailable page. The detection-centre variant was run instead.
4. The re-measurement covers h 0.672 and M3 only. Randoms are fresh (seed 20261119) with F1's acceptance rule but no minimum count. Some clusters keep 1-2 randoms.
5. The team's points are reduced shear. kappa at 1.6-2.4 Mpc is small, so the slope is taken equal to the Delta Sigma slope.

## Run commands and runtimes (from the lane folder)
| command | what it does | runtime |
|---|---|---|
| `python3 -I kxr1_extract.py ../../_external_data/kxr1/kids_cache ../../../_external_data/kids_lensing_zsplit/KiDS_DR4.1_ugriZYJHKs_SOM_gold_WL_cat.fits` | rebuilds the KiDS cache from the catalogue already on disk (21,262,011 rows, 0.42 GB peak; path relative to the repo's parent) | 8 s |
| `python3 -I kxr1_measure.py ../../_external_data/kxr1/kids_cache` | re-measurement | 238 s, 0.54 GB |
| `python3 -I kxr1_measure.py ../../_external_data/kxr1/kids_cache --mutate` | MU2 | 19 s |
| `python3 -I kxr1_internal.py kxr1_measure.npz` | test 2 (also run with `--mutate`) | < 1 s |
| `python3 -I kxr1_k24_extract.py ../../_external_data/kxr1/k24/x` | reads the team's figures | < 1 s |
| `python3 -I kxr1_test1.py` | test 1 (also run with `--mutate`) | 2 s |

Data: the arXiv source of 2402.08456 is 10.5 MB, the only download. The KiDS cache is 0.71 GB under `_external_data/kxr1/` and is not committed; it can be deleted.
