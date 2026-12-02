# DR4AN1 result -- is the orientation split tied to the external-field direction?

**POST HOC, INFORMATION ONLY.** A diagnostic of the measurement; no weight for or against any theory; no registered label changes. Criteria: `FROZEN_CRITERIA.md` (written before any run). Footings and releases are never pooled. DR3 is an earlier release, shown for comparison, not a result. **The fit errors are statistical only; the registered systematic error for the main wide-binary fit does not exist yet.**

## Words (pipeline's classing convention, as registered)

| release | footing | true split | N1 rank (of 200) | N1 p_hi | N3 rank (of 200) | N3 p_hi | word |
|---|---|---|---|---|---|---|---|
| DR4 | canonical | +0.2075 +- 0.0885 | 6 | 0.025 | 6 | 0.030 | **SPLIT NOT SPECIFIC TO THE FIELD DIRECTION** |
| DR4 | alt footing | +0.1075 +- 0.0911 | 22 | 0.110 | 28 | 0.135 | **SPLIT NOT SPECIFIC TO THE FIELD DIRECTION** |
| DR3 (earlier release) | canonical | +0.3200 +- 0.0767 | 7 | 0.030 | 4 | 0.015 | **SPLIT NOT SPECIFIC TO THE FIELD DIRECTION** |
| DR3 (earlier release) | alt footing | +0.3000 +- 0.0812 | 8 | 0.035 | 3 | 0.010 | **SPLIT NOT SPECIFIC TO THE FIELD DIRECTION** |

Read with care: on DR4 canonical the true split sits at the edge of the central 95 % (N1 p_hi = 0.025, N3 p_hi = 0.030; the word needs p_hi > 0.025 in one of the two). The word is reached by the margin of about one draw in 200. Under the frozen rule it is still the word.

## K0 reproduction (gate)

The pipeline's own `main()` was run inside the harness (argv `--catalog <csv>`, default seed 20261216) with `anisotropy_split` wrapped to record the generator state and inputs; nothing else was changed. Because `run_fit` bootstraps from the shared generator after the master MC, gate, spread check, eccentricity bracket and main fit, reproducing that full call order was required; every re-classed split starts from the generator state recorded at the footing's original `anisotropy_split` call.

| release | committed lines found verbatim | generic bearing = pipeline classes | re-classing harness = committed numbers | K0 |
|---|---|---|---|---|
| DR4 | True | True | True | PASS |
| DR3 | True | True | True | PASS |

| release | footing | gamma_par | gamma_perp | n_par / n_perp |
|---|---|---|---|---|
| DR4 | canonical | 1.0100 +- 0.0587 | 1.2175 +- 0.0662 | 3668 / 3748 |
| DR4 | alt footing | 1.0825 +- 0.0662 | 1.1900 +- 0.0625 | 3668 / 3748 |
| DR3 | canonical | 0.9000 +- 0.0250 | 1.2200 +- 0.0725 | 3056 / 3154 |
| DR3 | alt footing | 0.9000 +- 0.0312 | 1.2000 +- 0.0750 | 3056 / 3154 |

## N1 -- 200 random directions (uniform on the sphere, seed 20261202)

| release | footing | true | rank | p_hi | p_lo | p_abs | 2.5 / 50 / 97.5 % of draws | sd of draws | median quoted error of draws |
|---|---|---|---|---|---|---|---|---|---|
| DR4 | canonical | +0.2075 | 6 | 0.025 | 0.975 | 0.030 | -0.1776 / -0.0112 / +0.2052 | 0.1071 | 0.0902 |
| DR4 | alt footing | +0.1075 | 22 | 0.110 | 0.895 | 0.200 | -0.1276 / -0.0050 / +0.1628 | 0.0834 | 0.0911 |
| DR3 | canonical | +0.3200 | 7 | 0.030 | 0.970 | 0.030 | -0.2250 / -0.0162 / +0.3226 | 0.1460 | 0.1133 |
| DR3 | alt footing | +0.3000 | 8 | 0.035 | 0.965 | 0.035 | -0.2526 / -0.0162 / +0.3076 | 0.1444 | 0.1106 |

`p_abs` is the fraction of draws with |split| >= |true split|. The 200 directions include some close to the Galactic-centre axis, whose classes overlap the true classes; how the split varies with angle from that axis:

| release | footing | draws within 30 deg of the GC axis: n, mean split | draws more than 60 deg away: n, mean split |
|---|---|---|---|
| DR4 | canonical | 25, +0.1491 | 98, -0.0673 |
| DR4 | alt footing | 25, +0.0918 | 98, -0.0407 |
| DR3 | canonical | 25, +0.2598 | 98, -0.1005 |
| DR3 | alt footing | 25, +0.2382 | 98, -0.1013 |

## N2 -- rotation about the Galactic pole (b0 = 0) and the pole

Axes 180 deg apart give identical classes (the fold is axial), so the 12 rows are 6 distinct axes, listed in full.

| l0 | b0 | DR4 canonical | DR4 alt | DR3 canonical | DR3 alt |
|---|---|---|---|---|---|
| 0 | 0 | +0.2075 +- 0.0885 | +0.1075 +- 0.0911 | +0.3200 +- 0.0767 | +0.3000 +- 0.0812 |
| 30 | 0 | +0.0800 +- 0.0957 | +0.0500 +- 0.0938 | +0.0550 +- 0.1078 | -0.0225 +- 0.1152 |
| 60 | 0 | +0.0100 +- 0.0912 | +0.0175 +- 0.0887 | -0.0300 +- 0.1097 | -0.1150 +- 0.1105 |
| 90 | 0 | -0.0400 +- 0.0875 | +0.0375 +- 0.0916 | -0.1375 +- 0.1062 | -0.2225 +- 0.0993 |
| 120 | 0 | -0.0200 +- 0.0876 | +0.0475 +- 0.0879 | -0.0475 +- 0.1061 | +0.0050 +- 0.1097 |
| 150 | 0 | +0.0100 +- 0.0900 | -0.0025 +- 0.0894 | +0.1450 +- 0.1070 | +0.1750 +- 0.1080 |
| 180 | 0 | +0.2075 +- 0.0885 | +0.1075 +- 0.0911 | +0.3200 +- 0.0767 | +0.3000 +- 0.0812 |
| 210 | 0 | +0.0800 +- 0.0957 | +0.0500 +- 0.0938 | +0.0550 +- 0.1078 | -0.0225 +- 0.1152 |
| 240 | 0 | +0.0100 +- 0.0912 | +0.0175 +- 0.0887 | -0.0300 +- 0.1097 | -0.1150 +- 0.1105 |
| 270 | 0 | -0.0400 +- 0.0875 | +0.0375 +- 0.0916 | -0.1375 +- 0.1062 | -0.2225 +- 0.0993 |
| 300 | 0 | -0.0200 +- 0.0876 | +0.0475 +- 0.0879 | -0.0475 +- 0.1061 | +0.0050 +- 0.1097 |
| 330 | 0 | +0.0100 +- 0.0900 | -0.0025 +- 0.0894 | +0.1450 +- 0.1070 | +0.1750 +- 0.1080 |
| 0 | 90 | +0.0250 +- 0.0912 | +0.0275 +- 0.0946 | -0.0625 +- 0.1134 | -0.0425 +- 0.1108 |

## N3 -- 200 permutations of `pa_deg` among pairs (seed 20261203), true direction

| release | footing | true | rank | p_hi | p_lo | p_abs | 2.5 / 50 / 97.5 % of draws | mean | sd of draws | median quoted error |
|---|---|---|---|---|---|---|---|---|---|---|
| DR4 | canonical | +0.2075 | 6 | 0.030 | 0.975 | 0.075 | -0.2281 / -0.0012 / +0.2076 | -0.0058 | 0.1113 | 0.0899 |
| DR4 | alt footing | +0.1075 | 28 | 0.135 | 0.865 | 0.290 | -0.2279 / -0.0025 / +0.1681 | -0.0068 | 0.1052 | 0.0916 |
| DR3 | canonical | +0.3200 | 4 | 0.015 | 0.985 | 0.020 | -0.2375 / +0.0100 / +0.2509 | +0.0066 | 0.1299 | 0.1133 |
| DR3 | alt footing | +0.3000 | 3 | 0.010 | 0.990 | 0.010 | -0.2027 / +0.0137 / +0.2503 | +0.0144 | 0.1259 | 0.1117 |

The scatter of the null splits (sd of draws) is larger than the median quoted split error in every row: the hypot of the two per-half fit errors understates the split's spread under both nulls.
- DR4 canonical: sd/quoted = 1.19 (N1), 1.24 (N3); true split / N3 sd = +1.86.
- DR4 alt footing: sd/quoted = 0.92 (N1), 1.15 (N3); true split / N3 sd = +1.02.
- DR3 canonical: sd/quoted = 1.29 (N1), 1.15 (N3); true split / N3 sd = +2.46.
- DR3 alt footing: sd/quoted = 1.31 (N1), 1.13 (N3); true split / N3 sd = +2.38.

## N4 -- sample geometry at the true direction (median [16 %, 84 %])

**DR4**

| class | n | sep_kAU | d_pc | abs_b | b_gal | M_tot | v_perp_kms | log10y_canonical | log10y_alt footing | deep (log10 y < 0.5) can / alt |
|---|---|---|---|---|---|---|---|---|---|---|
| PARALLEL | 3668 | 4.05 [2.44, 9.28] | 180 [113, 229] | 39.2 [23.3, 61.5] | 15.5 [-49.3, 48.7] | 1.26 [0.851, 1.83] | 0.26 [0.122, 0.486] | 0.684 [-0.0228, 1.11] | 0.602 [-0.105, 1.03] | 1441 / 1599 |
| PERPENDICULAR | 3748 | 4.11 [2.44, 9.07] | 179 [115, 228] | 39.3 [23.1, 61.2] | 15.9 [-49.3, 49.3] | 1.25 [0.84, 1.83] | 0.264 [0.124, 0.48] | 0.643 [-0.0496, 1.12] | 0.561 [-0.131, 1.04] | 1551 / 1729 |

Two-sample KS D between classes (D sqrt(n_eff); 1.36 is the 5 % critical value): sep_kAU 0.0238 (1.02); d_pc 0.0169 (0.73); abs_b 0.0114 (0.49); M_tot 0.0185 (0.80); l_gal 0.0231 (1.00)

**DR3**

| class | n | sep_kAU | d_pc | abs_b | b_gal | M_tot | v_perp_kms | log10y_canonical | log10y_alt footing | deep (log10 y < 0.5) can / alt |
|---|---|---|---|---|---|---|---|---|---|---|
| PARALLEL | 3056 | 3.52 [2.35, 7.14] | 166 [105, 222] | 38.2 [22.5, 60.6] | -15.6 [-48.5, 47.4] | 1.41 [0.952, 1.97] | 0.302 [0.135, 0.557] | 0.823 [0.241, 1.18] | 0.741 [0.159, 1.1] | 851 / 986 |
| PERPENDICULAR | 3154 | 3.64 [2.35, 7.41] | 166 [104, 223] | 38.3 [23, 60.5] | -15.4 [-49.2, 47.9] | 1.38 [0.948, 1.98] | 0.301 [0.139, 0.557] | 0.797 [0.207, 1.19] | 0.715 [0.125, 1.11] | 938 / 1084 |

Two-sample KS D between classes (D sqrt(n_eff); 1.36 is the 5 % critical value): sep_kAU 0.0309 (1.22); d_pc 0.0152 (0.60); abs_b 0.0170 (0.67); M_tot 0.0216 (0.85); l_gal 0.0225 (0.89)

## N5 (added, information only, no word) -- the frame of the classing

`pa_deg` in both catalogues is measured east of CELESTIAL north (`catalog_builder/build_catalog.py`; `load_elbadry` in the pipeline does the same). `anisotropy_split` compares it with the bearing of the Galactic centre measured from GALACTIC north. The two norths differ by a position-dependent angle, so the pipeline's classes are not the sky-projected angle to the Galactic centre. (The harness's equatorial bearing was checked against astropy `position_angle` on six random positions: identical to 0.001 deg.) Taking the Galactic-centre bearing in the frame of `pa_deg`:

| release | pairs whose class changes | absolute north offset 16/50/84 % (deg) | footing | split (frame-consistent) | rank among the 200 N1 directions in the same frame | p_hi | p_lo |
|---|---|---|---|---|---|---|---|
| DR4 | 4257 (0.574) | 25.9/67.4/106.9 | canonical | -0.0175 +- 0.0911 | 122 | 0.615 | 0.395 |
| DR4 | 4257 (0.574) | 25.9/67.4/106.9 | alt footing | +0.0250 +- 0.0946 | 79 | 0.405 | 0.610 |
| DR3 | 3642 (0.586) | 27.8/68.4/110.3 | canonical | +0.1100 +- 0.1114 | 25 | 0.125 | 0.880 |
| DR3 | 3642 (0.586) | 27.8/68.4/110.3 | alt footing | +0.1975 +- 0.0999 | 3 | 0.025 | 0.990 |

Nothing in the frozen pipeline or the registered reading is changed by this lane; the frame point is passed to the lead as a finding about the classing rule.

## Twins (DR4 copies, in the git-ignored scratch folder)

T1 planted axis (l, b) = (90, 0). T1a (literal: v_perp x 1.05 on every pair perpendicular to it) is nearly degenerate with each half's anchored nuisance kappa, as noted in the criteria before running; it is reported with no weight. T1b plants only below the canonical anchor bins.

| twin | footing | planted pairs | change of split at the planted axis | largest change in the N2 scan at | pass |
|---|---|---|---|---|---|
| T1a_literal | canonical | 3711 | +0.0000 | (60.0, 0.0) | - |
| T1a_literal | alt footing | 3711 | +0.0000 | (120.0, 0.0) | - |
| T1b_deep | canonical | 1486 | +0.1150 | (90.0, 0.0) | PASS |
| T1b_deep | alt footing | 1486 | +0.1125 | (90.0, 0.0) | PASS |
| T2 random pa_deg | canonical | all | split +0.0100 +- 0.0920 | - | PASS |
| T2 random pa_deg | alt footing | all | split +0.0675 +- 0.0955 | - | PASS |

Harness VALIDATED (T1b and T2 both as stated). In the T1b scan the planted axis ties with its antipode (270, 0), which is the same axis.

## What could not be checked

- A systematic error for the split or for the main fit: none is registered; every error here is statistical.
- Whether the per-half fits sit on the edge of the fit grid matters on DR3: both DR3 PARALLEL fits read gamma = 0.9000, the lowest grid value (GRID 0.90-1.50), so their quoted errors are truncated and the DR3 true-direction split error is smaller than the typical null-draw error. DR4's four projected fits are off the edge.
- The N1 null keeps the pipeline's mixed-frame bearing for every direction, so it asks whether the GC direction is special under the rule as written; N5 is the only frame-consistent look, with no word.
- The twins use the DR4 footing's recorded generator state, not a fresh `main()` run on the planted copy.
- Correlations between draws (nearby directions share classes) are not modelled; the fractions are empirical ranks.

Runtime: DR4 57 s, DR3 52 s (one `main()` each, peak RSS about 4 GB per process, read from /usr/bin/time -l in the scratch folder, two processes at nice 15). N1 and N3 at the full 200 draws.

Files: `an1_harness.py`, `make_result.py`, `an1_dr4.out`, `an1_dr3.out`, `an1_dr4.json`, `an1_dr3.json` (every draw, the twins in `an1_dr4.json` keys T1 / T2 and in `an1_dr4.out`).

## Lead's independent check of the frame finding (added by the lead session after the agent's run)

A separate short calculation, not using the lane's harness: for the 7,416 pairs of the registered DR4 catalogue, the
bearing the frozen pipeline computes in `anisotropy_split` equals astropy's position angle from the star to
(l, b) = (0, 0) in the GALACTIC frame (largest difference 0.0 degrees), while the catalogue's `pa_deg` is measured from
CELESTIAL north (`build_catalog.py`, `frozen_cuts`). The position angle of the same direction measured from celestial
north differs from the pipeline's bearing by 25.9 / 67.4 / 106.9 degrees (16 / 50 / 84 %). Classing every pair with
both angles from celestial north changes the class of 4,257 of 7,416 pairs (57.4 %); the registered classing has 3,668
parallel pairs, the frame-consistent one 3,733. This confirms the agent's surprise 1. The frozen pipeline and the
registered fit lines are not edited; the registered main fit does not use the orientation and is not affected.
