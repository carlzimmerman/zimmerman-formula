# LCK3 sweep: every z ~ 0 determination of kappa, or of an a0 the record turns into kappa, that has a stated error

2026-12-21. A read-only sweep for LCK3 (criteria `../FROZEN_CRITERIA.md`, section 3). Numbers are copied as the files print them.
This file computes no consistency statistic and does not judge agreement. kappa = 1/2 stays FITTED. Footings are never pooled.
High-z a0(z) samples are left out.

## Conventions

- **Canonical footing:** rho_Lambda at H0 = 67.4, Omega_L = 0.6847. kappa = 1/2 gives a0 = 9.3603e-11.
- **Alt footing:** rho_crit. kappa = 1/2 gives a0 = 1.1312e-10. For the same a0, kappa_alt = 0.8275 kappa_can.
- **conv** marks a number this sweep converted; the source does not print it.
  - From an a0: kappa_can = a0 / 1.87206e-10, kappa_alt = a0 / 2.26240e-10.
  - Between footings: multiply or divide by 0.8275.
  - An error in dex is carried as the factor interval [k / 10^s, k x 10^s].
- **68 %** is the source's interval unless marked conv.
- **sys** says "none stated" when the source gives no systematic.
- **total** is the source's total. A total that is only a quadrature of the printed stat and sys is marked "(quad, conv)".
- **Paths** are relative to the repo root. Every script named was checked with `git ls-files` and is tracked, unless the row says otherwise.
- **Assumption short names:**
  - *mu*: the adopted law mu = x/(1+x) (simple nu, `nu_mono`).
  - *nu_e*: the exponential (RAR) kernel.
  - *sqrt*: g^2 = gN^2 + a0 gN.
  - *alpha1*: the record kernel of the sonnet p-series.
  - *round*: the algebraic law on the round (spherical) relation.
  - *disc*: the true disc field (QUMOND Poisson solve).
  - *RM-v / L1 / L2*: SHO36's three Milky Way versions. RM-v is baryons plus a round cloud, L1 the algebraic law on the in-plane field, L2 the full field in true disc geometry.
  - *ladder*: TRGB, Cepheid or SN distances.
  - *flow 73*: Hubble-flow distances at H0 = 73.
  - *tab 73*: SPARC's tabulated distances.

---

## Group 1. SPARC (rotation curves of SPARC galaxies)

All rows in this group use SPARC galaxies, so they are not independent of each other (see "Reuse" below).
**Representative by the frozen rule: SHO15.**

### 1a. The record's lanes of 12-21 (SHO swing)

| id | kappa can | kappa alt | stat | sys | total | 68 % (can / alt) | H0 for distances | data, N | assumptions | script | source |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **SHO15 final** | **0.533** | **0.441** | 0.039 / 0.032 | 0.078 / 0.065 | 0.087 (16.4 %) / 0.072 (16.4 %) | 0.452-0.628 / 0.374-0.519 (95 %: 0.386-0.735 / 0.320-0.608) | 67.4 | routes A + B below, combined (A weight 0.30) | mu; M/L: route A none fitted, route B four nuisances per galaxy integrated out; round | `closure_2026_12_21/SHO_shutoff_swing/SHO15_measured_kappa/sho15_fit.py` (also `sho15.py`, `sho15_core.py`) | SHO15 `RESULT.md` lines 1, 10, 11 |
| SHO15 cautious reading (route B pull-back not trusted; computed after the result) | 0.53 | 0.44 | - | - | 21.5 % | 0.42-0.65 / 0.35-0.54 | 67.4 | as SHO15 | as SHO15 | as SHO15 | SHO15 `RESULT.md` line 19 |
| SHO15, one disc-geometry sign | 0.542 | 0.449 conv | - | - | 19.5 % | - | 67.4 | as SHO15 | as SHO15, disc sign fixed | as SHO15 | SHO15 `RESULT.md` line 16 |
| SHO15 route A | 0.499 | 0.413 | 11.3 % | 28.6 % | - | - | 67.4 | outer points of gas-dominated galaxies, 41 galaxies, 257 points; a0 9.34e-11 | mu; no nuisance fitted; round | as SHO15 | SHO15 `RESULT.md` line 54 |
| SHO15 route B | 0.548 | 0.453 | 7.7 % | 18.2 % | - | - | 67.4 | whole relation, 149 galaxies, 2700 points; a0 1.03e-10 | mu; four nuisances per galaxy integrated out; round | as SHO15 | SHO15 `RESULT.md` line 55 |
| SHO15, all one-sided effects applied | 0.519 | 0.430 | - | - | - | - | 67.4 | as SHO15 | as SHO15 | as SHO15 | SHO15 `RESULT.md` line 78 |
| **SHO23 final** (true disc field) | 0.494 | 0.409 | 0.042 / 0.035 | 0.081 / 0.067 | 0.092 (18.5 %) / 0.076 (18.5 %) | 0.411-0.595 / 0.340-0.492 (95 %: 0.344-0.711 / 0.285-0.588) | 67.4 | route (b): 149 galaxies, 2607 points; a0 9.26e-11 | mu; four nuisances per galaxy; disc | `closure_2026_12_21/SHO_shutoff_swing/SHO23_disc_field_kappa/sho23_fit.py` (also `sho23.py`, `sho23_solver.py`, `sho23_after.py`) | SHO23 `RESULT.md` lines 1, 10, 11, 16 |
| SHO23 route (a) | 0.522 | 0.432 | 11.7 % | 27.4 % | - | - | 67.4 | gas-dominated outer points, 40 galaxies, 246 points; a0 9.77e-11 | mu; disc (round on the same points: 0.489 / 0.405) | as SHO23 | SHO23 `RESULT.md` line 15 |
| SHO23 without trusting the pull-back | 0.502 | 0.416 | - | - | 25.7 % | - | 67.4 | as SHO23 | as SHO23 | as SHO23 | SHO23 `RESULT.md` (section 1 notes) |
| SHO7 (shape test, F1 family) | 0.551 | 0.456 | 0.038 dex | 0.018 dex | - | - | tab 73 (0.535 if distances made consistent, per SHO15 section 2) | 149 galaxies; log10 a0 -9.986 (1.03e-10) | F1 family; M/L per galaxy; round | `closure_2026_12_21/SHO_shutoff_swing/SHO7_shape_test/sho7_fit.py` | SHO7 `RESULT.md` line 13 |

SHO23 carries a warning in its first line: the whole sample fits worse with the true disc field (SHO23 section 3).

### 1b. Earlier SPARC lanes with a stated error

| id | kappa can | kappa alt | stat | sys | total | 68 % | H0 for distances | data, N | assumptions | script | source |
|---|---|---|---|---|---|---|---|---|---|---|---|
| K558-A (MNRAS v3, BTFR) | 0.450 +- 0.073 | 0.372 +- 0.060 conv | - | - | 0.073 | - | 67.4 (consistent distances) | SPARC BTFR (K406 sample) | BTFR; M/L 0.70; round | `qwen_claude_field_theory/papers_2026/mnras_submission_2026_v3/paper_numbers.py` | `.../mnras_submission_2026_v3/paper_numbers.out` line 41; SHO15 `RESULT.md` line 36 |
| K558-B | 0.58 +- 0.18 | 0.480 +- 0.149 conv | bootstrap 0.102 | bulge M/L 0.124 | 0.18 | - | 67.4 | SPARC relation shape, free vertical offset | usual law; M/L 0.6, bulge 0.7 | as K558-A | `paper_numbers.out` line 65; SHO15 `RESULT.md` line 37 |
| K558-C | 0.43 +- 0.08 (0.434) | 0.359 +- 0.066 conv | 0.040 | gas 0.039, transition 0.053 | 0.08 | - | 67.4 | SPARC, profile likelihood (K159 sample) | usual law (sqrt gives 0.539); M/L free per galaxy | as K558-A | `paper_numbers.out` line 73; SHO15 `RESULT.md` line 38 |
| CFG290 R2a | 0.430 +- 0.070 | 0.356 +- 0.058 conv | - | - | 0.070 | - | 73 | SPARC (referee check) | as printed | `campaign_fresh_gravity/CFG290_mnras_v3_referee/cfg290_referee_checks.py` | `cfg290_referee_checks.out` line 42 |
| CFG290 R2b | 0.416 +- 0.068 | 0.344 +- 0.056 conv | - | - | 0.068 | - | 73 | SPARC (referee check) | as printed | as R2a | `cfg290_referee_checks.out` line 43 |
| K368 (TLS) | 0.413 +- 0.095 (WLS 0.374; ladder only 0.537) | 0.342 +- 0.079 conv | - | - | 0.095 | - | 73 | 27 gas-dominated galaxies, line g^2 - gN^2 = a0 gN | sqrt; M/L 0.5 | `real_research/kappa_gas_dominated_2026.py` | register `campaign_fresh_gravity/CFG894_kappa_campaign_ledger/kappa_attempts_register.csv` row K368; SHO15 `RESULT.md` line 33 |
| K004 / p03 (record kernel) | 0.575 +- 0.031 | 0.476 +- 0.026 (printed, "rho_total") | 5.44 % (galaxy-clustered) | none stated | - | - | not restated | SPARC; a0_hat 1.0766e-10 | alpha1; M/L free 0.05-3 | `sonnet55_push/puzzle_32pi/p03_egb_and_data.py` | `sonnet55_push/puzzle_32pi/p03_egb_and_data.out` line 13; `sonnet55_push/equations/README.md` line 8 |
| v01 "thisA1" | 0.579 +- 0.048 conv | 0.479 +- 0.039 conv | 0.089e-10 | none stated | - | - | not restated | SPARC; a0 1.0833e-10 | alpha1; M/L free 0.05-3 | `sonnet55_push/puzzle_32pi/agents/V_evidence_for_the_coefficient/` | `.../v01_determinations_table.out` line 23 |
| KGD1 S1 | 0.562 | 0.464 | 0.0413 dex (bootstrap) | 0.0396 dex (distance) | 0.0572 dex | [0.492, 0.640] / [0.408, 0.530] | as G10a (not restated) | G10a SPARC; a0 1.0510e-10 | QX8 grader; U free per galaxy | `closure_2026_12_10/KGD1_kappa_by_data/kgd1.py` | KGD1 `RESULT.md` line 16 |
| KGD1 S2 = XKP1 RAR | 0.574 | 0.475 | 0.0305 dex | 0.1235 dex | - | [0.429, 0.769] / [0.355, 0.637] | as XKP1 | SPARC (same galaxies as S1) | RAR; U_d fixed 0.5 | `closure_2026_12_10/XKP1_share_kappa_tie/xkp1_rar.py` | KGD1 `RESULT.md` lines 32, 114 |
| KT23 (ladder, primary) | 0.601 +- 0.139 | 0.497 +- 0.115 | sigma_ln 0.145 | upsilon 0.166, gas 0.021, ladder 0.067 | sigma_ln 0.231 | - | ladder | 19 ladder galaxies; a0 1.1246e-10 | mu (simple nu) | `rebuild_2026_10_22/KT23_ladder_distance_kappa/kt23.py` | `kt23.out` lines 7-8 |
| KT23 beside: standard nu | 0.749 +- 0.170 | 0.620 +- 0.141 conv | - | - | 0.170 | - | ladder | as KT23 | standard nu | as KT23 | `kt23.out` line 12 |
| KT23 beside: + Ursa Major | 0.518 +- 0.131 | 0.429 +- 0.108 conv | - | - | 0.131 | - | ladder + UMa | as KT23 + UMa | mu | as KT23 | `kt23.out` line 16 |
| KT23 beside: flow at 73 | 0.584 +- 0.219 | 0.483 +- 0.181 conv | - | - | 0.219 | - | flow 73 | flow galaxies | mu | as KT23 | `kt23.out` line 20 |
| p64 E1 pooled | 0.593 | 0.490 conv [0.417, 0.576] | - | - | 0.070 dex | [0.504, 0.696] conv | ladder (TRGB) | 10 TRGB gas-dominated galaxies (CFG449 S0 sample); log a0 -9.955 | as p64 | `sonnet55_push/puzzle_32pi/p64_raw_sparc_minimal/p64_raw_sparc_minimal.py` | p64 `README.md` line 18 |
| p64 E2 median | 0.557 (BAO+BBN 0.541) | 0.461 conv | - | - | 0.123 dex | [0.419, 0.739] conv | ladder | as E1; log a0 -9.982 | as p64 | as E1 | p64 `README.md` line 19 |
| p64 E3 | 0.614 | 0.507 conv | - | - | 0.091 dex | [0.497, 0.756] conv | ladder | as E1; log a0 -9.940 | as p64 | as E1 | p64 `README.md` lines 20-21 |
| p64 E4 | 0.589 | 0.487 conv | - | - | 0.084 dex | [0.485, 0.714] conv | ladder | as E1; log a0 -9.958 | as p64 | as E1 | p64 `README.md` lines 20-21 |
| CFG397 B ladder (NOT ESTABLISHED) | 0.595 conv | 0.493 conv | - | - | 0.071 dex | [0.505, 0.701] conv | ladder | 10 galaxies, 108 points; log a0 -9.953 | gas-only rung | `campaign_fresh_gravity/CFG397_gas_only_a0_rung/cfg397_gas_rung.py` | CFG397 `README.md` line 8 |
| CFG449 (NOT ESTABLISHED) | 0.456 conv | 0.377 conv | - | - | 0.090 dex | [0.370, 0.561] conv | ladder + Iorio / EDD | 12 galaxies; log a0 -10.069 (8.54e-11) | gas-only rung | `campaign_fresh_gravity/CFG449_a0_rung_iorio_edd/cfg449_rung.py` | CFG449 `README.md` |
| CFG442 combined S0+SR+LT (would-be primary; LT report-only after the C2 fail) | 0.524 conv | 0.434 conv | - | - | 0.096 dex | [0.420, 0.654] conv | mixed | 17 galaxies, 234 points; log a0 -10.008 | gas-only rung | `campaign_fresh_gravity/CFG442_a0_rung_expansion/cfg442_rung.py` | CFG442 `README.md` line 22 |
| CFG493 P1 (SPARC gas points, ladder) | 0.516 +- 0.167 | 0.427 +- 0.138 | - | shared gas-scale floor 0.0385 dex inside | 0.141 dex | - | ladder | 12 galaxies; log a0 -10.015 | mu; gas points | `campaign_fresh_gravity/CFG493_kappa_combined/cfg493_kappa_combined.py` | `cfg493_kappa_combined.out` line 31 |
| S3 rebuilt P1 (v3 AQUAL disc field) | 0.559 conv | 0.463 conv | - | - | 0.1494 dex | [0.396, 0.789] conv | ladder | as CFG493 P1 | v3 AQUAL disc field | `rebuild_2026_10_22/S3_v3_mw_seals/s3_partB_kappa.py` | `s3_partB_kappa.out` line 27 |
| hunt 64 rebuilt (deep tail) | 0.482 +- 0.081 | 0.399 +- 0.067 conv | - | coherent terms included | 0.081 | - | tab | SPARC deep tail | as h103 | `hunt_2026/h103_deep_tail_error_budget.py` | `h103_deep_tail_error_budget.out` line 127 |
| hunt 64, f_*,loc < 0.2 | 0.393 +- 0.067 | 0.325 +- 0.055 conv | - | as above | 0.067 | - | tab | deep tail, stars under 20 % locally | as h103 | as above | `h103_deep_tail_error_budget.out` line 128 |
| h121 a0(gas) | 0.499 conv | 0.413 conv | 0.058 dex | cuts 0.010, gas calibration 0.038, 10 % distance scale 0.092 dex | 0.116 dex | [0.382, 0.651] conv | tab | 27 calibrators (188 deep-tail points), 55 of 56 targets; a0 9.3332e-11; Upsilon 0.5339 | as h121 | `hunt_2026/h121_gas_calibration_transfer.py` | `h121_gas_calibration_transfer.out` lines 21, 52 |
| hunt R1 deep tail, M/L-free | 0.393 conv | 0.325 conv | 0.065 dex | - | 0.104 dex | [0.309, 0.500] conv | tab | SPARC deep tail, f_*,loc < 0.2; a0 7.361e-11 | M/L-free rung | `hunt_2026/h123_h125_the_ladder.py` | `h123_h125_the_ladder.out` lines 25, 104 |
| hunt R2 gas-dominated outermost point | 0.417 conv | 0.345 conv | 0.080 dex | - | 0.114 dex | [0.321, 0.543] conv | tab | 21 discs; a0 7.816e-11 | M/L-free rung | as R1 | `h123_h125_the_ladder.out` lines 26, 105; `h124_stellar_mass_free_a0.out` |
| hunt R3 BTFR f_gas > 0.7 | 0.382 conv | 0.316 conv | 0.080 dex | - | 0.114 dex | [0.294, 0.497] conv | tab | a0 7.156e-11 | M/L-free rung | as R1 | `h123_h125_the_ladder.out` lines 27, 106 |
| h102 ladder (distance error < 12 %) | 0.485 conv | 0.401 conv | - | - | 0.104 dex | [0.382, 0.616] conv | ladder | 8 galaxies, 70 points; a0 9.078e-11 | M/L-free | `hunt_2026/h102_gas_dominated_a0.py` | `h102_gas_dominated_a0.out` line 76 |
| h94 (TRGB, Upsilon-free) | 0.365 +- 0.107 conv | 0.302 +- 0.088 conv | - | - | 2.0e-11 | - | TRGB | 12 gas-dominated galaxies; a0 6.841e-11 | as h94 | `hunt_2026/h94_distances_from_lambda.py` | `h94_distances_from_lambda.out` line 45 |
| h101 SPARC median | 0.628 +- 0.087 conv | 0.520 +- 0.072 conv | 1.63e-11 | none stated | - | - | tab | 128 galaxies; a0 1.176e-10 | as h101 | `hunt_2026/h101_fdm_inversion_surveys.py` | `h101_fdm_inversion_surveys.out` line 66 |
| k01 shape-only slope | 0.523 +- 0.097 conv | 0.433 +- 0.080 conv | 1.81e-11 | none stated | - | - | tab | SPARC; a0 9.7904e-11 | shape-only estimator | `hunt_2026/k01_shape_only_estimators.py` | `k01_shape_only_estimators.out` line 63 |
| k07 M/L marginalised | 0.702 conv | 0.581 conv | - | - | 0.059 dex | [0.613, 0.804] conv | tab | SPARC curve shapes; a0 1.314e-10; Upsilon median 0.439 | M/L marginalised | `hunt_2026/k07_shape_marginalised_a0.py` | `k07_shape_marginalised_a0.out` line 31 |
| A0R1 | 0.605 +- 0.038 conv | 0.500 +- 0.032 conv | 0.072e-10 | none stated | - | - | tab | SPARC; a0* 1.132e-10 | M/L 0.5 disc / 0.7 bulge | `closure_2026_11_19/A0R1_a0_reanchor_check/a0r1.py` | A0R1 `RESULT.md` line 20 |
| AG4f n = 1 | 0.501 conv | 0.414 conv | 0.034 dex | none stated | - | [0.463, 0.542] conv | not restated | SPARC; a0 9.376e-11 | n = 1 interpolation | `argon_push/AG4f_footing_law_pairing/ag4f.py` | AG4f `README.md` line 15 |
| AG4f n = 2 | 0.619 conv | 0.512 conv | 0.032 dex | none stated | - | [0.575, 0.666] conv | not restated | SPARC; a0 1.159e-10 | n = 2 interpolation | as above | AG4f `README.md` line 16 |
| p41 calibrated Upsilon | 0.564 +- 0.090 conv | 0.466 +- 0.075 conv | 16.0 % (bootstrap) | kernel 12.0 % | - | 1a0 68 %: 9.348e-11 to 1.273e-10 (0.499-0.680 / 0.413-0.563 conv) | not restated | SPARC; a0 1.055e-10; Upsilon* 0.647 | RAR vs framework kernel | `sonnet55_push/puzzle_32pi/p41_pin_mass_to_light.py` | `p41_pin_mass_to_light.out` lines 3, 10 |
| p46 all gas points | 0.481 +- 0.069 conv | 0.398 +- 0.057 conv | 14.3 % | none stated | - | - | mixed | 19 galaxies, 124 points; a0 8.999e-11 | gas points | `sonnet55_push/puzzle_32pi/p46_gas_points_trgb.py` | `p46_gas_points_trgb.out` line 4 |
| p50 (cut 0.7, original TRGB/Ceph) | 0.642 +- 0.108 conv | 0.531 +- 0.089 conv | 16.8 % | none stated | - | - | ladder | 10 galaxies; a0 1.202e-10 | as p50 | `sonnet55_push/puzzle_32pi/p50_cf4_distances.py` | `p50_cf4_distances.out` line 9 |
| DeepSeek A51 SPARC (printed as kappa_P3, i.e. alt) | 0.4317 (printed kappa_DE) | 0.3572 +- 0.0335 (stat) | 0.0335 | estimator half-span 20.8 % | 0.371 +- 0.119 (MC product line 129: 0.3711 +- 0.0274) | - | not checked | 171 galaxies, 3375 points; a0 8.08147e-11 | chi2, free Upsilon | `deepseek_push/DS_FINAL_2026_10_21/A51_kappa_measured/a51_checks.py` | `a51.out` lines 33, 63, 129 |
| DeepSeek A14 (Upsilon free) | 0.3538 +- 0.1060 (on rho_DE) | 0.293 +- 0.088 conv | 6.09 % | scatter 20.13 %, distance 16.08 %, law 9.97 %, helium 2.23 % | 29.97 % (quad) | - | 73 vs 67.4 in the budget | SPARC (sample as in A14); a0 6.6198e-11 | free M/L channel | `deepseek_push/DS_FINAL_2026_10_21/A14_upsilon_free/` | `a14.out` lines 99, 105-112 |
| LAM1 SPARC refit (agent scan) | 0.4516 +- 0.0433 | 0.374 +- 0.036 conv | - | - | 0.0433 | - | not stated | SPARC | not stated | **none committed** | `closure_2026_12_18/LAM1_lambda_discriminator/LAM1_DISCRIMINATOR.md` lines 25-31 |
| KR21 SPARC RAR-exp | 0.4791 +- 0.060 | 0.396 +- 0.050 conv | - | - | 0.060 | - | not stated | SPARC ("independent SPARC fit quoted in the red team") | nu_e | **none committed** | `closure_2026_12_18/KR21_kappa_redteam_closure/KR21_REDTEAM_CLOSURE.md` lines 85-100 |

Values with no stated error were left out. They include: K019 0.47, K042 0.67, K047 0.48, K048 0.48, K050 0.48, K052 0.62 / 0.37, K159 0.459, SHO15's K-row table (`RESULT.md` lines 28-41), and K670 p64-B 0.557.

### 1c. Published values that the record converts to kappa

These are the authors' numbers converted by the record. The data are SPARC except BBS91 and McG12.

| id | kappa can | kappa alt | stat | sys | total | H0 | data | assumptions | record script | source |
|---|---|---|---|---|---|---|---|---|---|---|
| McGaugh+2016 (MLS16), a0 1.20 +- 0.02 +- 0.24 | 0.641 +- 0.129 | 0.530 | 0.02e-10 | 0.24e-10 | 0.24e-10 | 73 (SPARC) | SPARC RAR, 153 galaxies | RAR; M/L 0.5 disc, 0.7 bulge | `paper_numbers.py` | `paper_numbers.out` lines 85-89; `v01_determinations_table.out` line 6 |
| Desmond 2023, 1.19 +- 0.04 +- 0.09 | 0.636 +- 0.053 | 0.526 | 0.04e-10 | 0.09e-10 | 0.10e-10 | SPARC | SPARC RAR | RAR; lognormal priors; D, i, L free | as above | `paper_numbers.out` lines 85-89; `v01` line 19 |
| FINAL16 kappa_REAL (external RAR 1.20e-10) | 0.6414 +- 0.0107 +- 0.1283 | 0.531 conv | 0.0107 | 0.1283 | - | SPARC | as McGaugh+2016 | RAR | FINAL16 lane | `closure_2026_11_11/FINAL16_kappa_real/RESULT.md` line 28 |
| BBS91 (Begeman, Broeils, Sanders 1991), 1.20 +- 0.27 | 0.641 +- 0.144 conv | 0.530 +- 0.119 conv | 0.27e-10 | 0 | - | as published | pre-SPARC rotation curves | standard mu; M/L per galaxy free | v01 | `v01_determinations_table.out` line 4 |
| McG12 BTFR, 1.3 +- 0.3 | 0.694 +- 0.160 conv | 0.575 +- 0.133 conv | 0.3e-10 | 0 | - | as published | gas-rich galaxies | deep-MOND V_f^4 | v01 | `v01_determinations_table.out` line 5 |

---

## Group 2. Milky Way (Gaia DR4 rotation curve and DR4 tracers)

Every row here uses the same DR4 curve (`release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json`, 39 bins, 6.2-26.7 kpc), unless the row says otherwise.
- Distances are from parallaxes; H0 enters only through the density.
- **Representative by the frozen rule: SHO36 L2.** The error is the facing side of its five-row baryon envelope; its central-baryon 68 % is information.

| id | kappa can | kappa alt | 68 % (can / alt) | 95 % | five-row baryon envelope (sys) | data | assumptions | script | source |
|---|---|---|---|---|---|---|---|---|---|
| **SHO36 L2** | **0.545** | **0.453** | 0.462-0.639 / 0.383-0.529 | 0.389-0.745 / 0.322-0.617 | **0.430-0.701 / 0.356-0.581** | DR4 curve, 39 bins | L2 (true disc field); KAP1's kernel; five baryon rows | `closure_2026_12_21/SHO_shutoff_swing/SHO36_mw_true_law/sho36.py` | SHO36 `RESULT.md` lines 18-23 (L2: 20, 23) |
| SHO36 L1 | 0.580 | 0.480 | 0.493-0.680 / 0.408-0.563 | 0.415-0.792 / 0.344-0.656 | 0.454-0.752 / 0.376-0.623 | as above | L1 (in-plane field) | as above | same lines |
| SHO36 RM-v | 0.580 | 0.483 | 0.495-0.678 / 0.410-0.561 | 0.420-0.786 / 0.348-0.651 | 0.466-0.736 / 0.386-0.609 | as above | RM-v | as above | same lines |
| SHO36, adopted kernel (RM-v / L1 / L2) | 0.593 / 0.585 / 0.550 | 0.490 / 0.485 / 0.455 | - | - | - | as above | adopted kernel | as above | SHO36 `RESULT.md` line 25 |
| KAP1 = KDR4 (B1, central stellar mass) | 0.580 | 0.4825 | 0.4975-0.6775 / 0.4125-0.5600 | 0.420-0.785 / 0.350-0.650 | B1 envelope 0.4675-0.7350 / 0.3875-0.6075 | DR4 curve, 39 bins, MWB1 covariance | RM-v class; KAP1 kernel; a0 1.086e-10 / 1.090e-10 | `closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/kdr4_scan.py` | KAP1 `RESULT.md` lines 7-12 |
| KDR4 in FTG1 (log a0) | 0.580 conv [0.489, 0.688] | 0.4825 conv [0.4075, 0.5714] | - | - | stat 0.0671, sys (stellar mass) 0.0315, total 0.0741 dex (alt: -9.9619 +- 0.0734) | as KAP1 | as KAP1 | `closure_2026_12_03/FTG1_footing_comparison_across_record/ftg1.py` | FTG1 `RESULT.md` lines 50-64; `ftg1.out` lines 35-54 |
| KGD1 M1 (= KDR4, stellar mass profiled) | 0.580 | 0.4825 | [0.495, 0.685] / [0.410, 0.565] | - | - | as KAP1 | as KAP1 | `kgd1.py` | KGD1 `RESULT.md` line 18 |
| MWA0 D1 (DeepSeek, 40 of 41 bins) | 0.5760 +- 0.0979 | 0.4770 +- 0.0811 | 0.4859-0.6818 / 0.4025-0.5647 | - | - | 40 bins (LFL1 41-bin curve) | RM-v; McMillan17 baryons; a0 (1.0783 +- 0.0183)e-10 | `deepseek_push/AGENTS_2026_12_21_DR4_SWING7/MWA0_a0_from_dr4_curve/mwa0_run.py` | MWA0 `RESULT.md` lines 24-25 |
| A0V1 RR (DR4 RR Lyrae, outer) | 0.4300 +- 0.0833 | 0.3560 +- 0.0690 | - | - | - | 4 bins | as A0V1; a0 (0.8050 +- 0.1560)e-10 | `deepseek_push/AGENTS_2026_12_21_DR4_SWING8/A0V1_a0_vote_dr4_probes/a0v1_run.py` | A0V1 `RESULT.md` line 38 |
| A0V1 SB1RR | 0.4820 +- 0.0652 | 0.3995 +- 0.0540 | - | - | - | SB1 curve + RR | as A0V1 | as above | `a0v1.out` lines 136-137 |
| A0V1 SB1BHB | 0.5535 +- 0.0749 | 0.4585 +- 0.0620 | - | - | - | SB1 curve + BHB | as A0V1 | as above | `a0v1.out` lines 138-139 |
| OCR1C CEP refit, "nofar" | 0.9625 +- 0.0931 | 0.7975 +- 0.1201 | - | - | - | OCR1 Cepheids, far stars removed | as A0V1 CEP | `closure_2026_12_21/OCR1C_corrected_parallax_gate/ocr1c_a0fit.py` | `ocr1c_a0fit.out` |
| OCR1C CEP refit, "clean5" | 0.9515 +- 0.0931 | 0.7885 +- 0.1194 | - | - | - | OCR1 Cepheids, cleaned | as A0V1 CEP | as above | `ocr1c_a0fit.out` |

Baryon-model variants of KDR4. These are the same curve with other Milky Way baryons. log a0 is printed and kappa is conv:

| id | log a0 | kappa can conv [68 %] | kappa alt conv [68 %] | source |
|---|---|---|---|---|
| MWS1 N1 | -9.7086 +- 0.0883 | 1.045 [0.853, 1.281] | 0.865 [0.706, 1.060] | `closure_2026_12_07/MWS1_milky_way_stellar_mass_census/run/N1/rows.out` lines 20-21 |
| MWS1 N2 | -9.9550 +- 0.0725 | 0.592 [0.501, 0.700] | 0.490 [0.415, 0.579] | `.../run/N2/rows.out` lines 20-21 |
| MWS1 N3 | -9.8483 +- 0.0779 | 0.757 [0.633, 0.906] | 0.627 [0.524, 0.750] | `.../run/N3/rows.out` lines 20-21 |
| MWS1 mcm (= KDR4) | -9.9643 +- 0.0741 | 0.580 [0.489, 0.688] | 0.480 [0.405, 0.569] | `.../run/mcm/rows.out` lines 20-21 |
| MWS2 L1 | -9.7148 +- 0.0866 | 1.030 [0.844, 1.257] | 0.852 [0.698, 1.040] | `closure_2026_12_07/MWS2_lian_profile_milky_way/run/log_rows_L1.txt` line 25 |
| MWS2 L2 | -9.8219 +- 0.0856 | 0.805 [0.661, 0.980] | 0.666 [0.547, 0.811] | `closure_2026_12_07/MWS2_lian_profile_milky_way/run/log_rows_L2.txt` line 25 |
| MWH1 H1 | -9.7191 +- 0.0749 | 1.020 [0.858, 1.212] | 0.844 [0.710, 1.003] | `closure_2026_12_07/MWH1_halo_free_mw_census/run/mwh1_grade.out` lines 22-31 |
| MWH1 H2 | -9.8301 +- 0.0760 | 0.790 [0.663, 0.941] | 0.654 [0.549, 0.779] | same |
| MWH1 H3 | -9.9016 +- 0.0763 | 0.670 [0.562, 0.799] | 0.554 [0.465, 0.661] | same |

MWH1 itself prints kappa only after pooling with CFG493: 0.735 +- 0.101, 0.622 +- 0.086 and 0.561 +- 0.078. Those are pooled numbers, not Milky Way rows.
MWH1's scripts are in its `run/` folder (`mwh1_grade.py`, `mwh1_run.py`, `mwh1_census.py`). No tracked script was found in the MWS1 or MWS2 folders; their rows come from run logs.

Local Milky Way, a different observable from the same DR4 data:

| id | value | error | assumptions | script | source |
|---|---|---|---|---|---|
| OORT1 local a0_eff | 2.822598e-10; kappa_eff 1.5077 / 1.2476 (printed) | +- 1.315e-10 (kappa_eff +- 0.702 / +- 0.581 conv) | Oort constants, local volume, plane reading; McMillan 2017 baryons | `deepseek_push/AGENTS_2026_12_21_DR4_SWING10/OORT1_oort_constants_local_volume/oort1_run.py` | OORT1 `RESULT.md` lines 66-76 |
| O03 deep, a0_eff / a0 | 1.389 +- 0.355 (ratio only, footing not converted) | as printed | as O03 | `deepseek_push/` | `deepseek_push/O03_mw_deep.out` line 83 |

---

## Group 3. Weak lensing (KiDS-1000 isolated lenses of Brouwer et al. 2021, "B21")

All rows use B21's ESD tables, which carry flat-LCDM lens distances. The density is at H0 = 67.4 (`w4_06.py` line 37).
- **Representative by the frozen rule:** the lensing value with the smallest total error that states a systematic and has a committed script. Two rows qualify, W4-06 PRIMARY and KGD1 L1 (see the note after the table).

| id | kappa can | kappa alt | stat (68 %) | sys | total | data, N | assumptions | script | source |
|---|---|---|---|---|---|---|---|---|---|
| **W4-06 PRIMARY** | **0.520 +- 0.091 +- 0.235** | **0.430 +- 0.075 +- 0.195** | [0.433, 0.614] / [0.358, 0.509] | +-0.235 / +-0.195 (lens M* +-0.2 dex); envelope 0.406-0.877 / 0.336-0.726 | sigma_total / kappa 48.5 % (0.252 / 0.209 quad, conv) | B21 isolated blue lenses, window g_bar 10^-13.3 to 10^-11.9, 6 points | nu_simple (nu_e gives the same 0.520 / 0.430) | `why_4_puzzle/W4_06_lensing_kappa/w4_06.py` | W4-06 `README.md` lines 28-29, 34, 52; `w4_06.out` lines 9-47 |
| W4-06 extended window | 0.455 | 0.377 | [0.385, 0.531] / [0.318, 0.440] | as PRIMARY | - | B21 blue, wider window | nu_simple | as above | `w4_06.out` lines 9-47 |
| W4-06 all 15 blue points | 0.481 | 0.398 | [0.425, 0.540] / [0.352, 0.447] | as PRIMARY | - | B21 blue, 15 points | nu_simple | as above | `w4_06.out` lines 9-47 |
| **KGD1 L1** | **1.009** | **0.836** | 0.0210 dex | 0.1780 dex (M* +-0.17 dex) | **0.1792 dex**; [0.669, 1.525] / [0.553, 1.262] | B21 Fig 4-5 C1, all isolated lenses, full covariance | as KGD1 | `closure_2026_12_10/KGD1_kappa_by_data/kgd1.py` | KGD1 `RESULT.md` line 17 |
| KGD1 L1r = CFG493's KiDS late z 0.20 | 0.835 | 0.691 | stat only, -9.806 +- 0.105 dex | none stated | - | KiDS lenses at z 0.20 | as CFG493 | `kgd1.py`; FTG1 | KGD1 `RESULT.md` line 33; `ftg1.out` lines 35-54 |
| W4-10 blue | 0.520 | 0.430 conv | as W4-06 | none stated in W4-10 | - | B21 blue | nu_simple | `why_4_puzzle/W4_10_one_kappa_lensing/w4_10.py` | W4-10 `README.md` |
| W4-10 red | 1.293 | 1.070 conv | [1.168, 1.424] | none stated | - | B21 red | as above | as above | W4-10 `README.md` |
| W4-10 Sersic n < 2 | 0.571 | 0.473 conv | [0.480, 0.670] | none stated | - | B21 | as above | as above | W4-10 `README.md` |
| W4-10 Sersic n > 2 | 1.320 | 1.092 conv | [1.191, 1.457] | none stated | - | B21 | as above | as above | W4-10 `README.md` |
| W4-10 mass bins | 1.029 / 1.033 / 0.953 / 1.159 | x 0.8275 conv | as printed | none stated | - | B21 | as above | as above | W4-10 `README.md` |
| W4-10 all KiDS | 1.058 | 0.875 conv | [0.984, 1.135] | none stated | - | B21 all | as above | as above | W4-10 `README.md` |
| W4-10 all KiDS with hot gas | 0.924 | 0.765 conv | [0.862, 0.987] | none stated | - | B21 all | plus hot gas | as above | W4-10 `README.md` |
| W4-10 GAMA | 1.522 | 1.259 conv | [1.163, 1.932] | none stated | - | B21 GAMA | as above | as above | W4-10 `README.md` |
| W4-10 post-hoc IMF: red / n > 2 | 0.731 [0.658, 0.809] / 0.784 [0.705, 0.867] | x 0.8275 conv | as printed | post hoc | - | B21 | IMF changed after the result | as above | W4-10 `README.md` |
| B21 published g-dagger | 0.641 +- 0.139 conv | 0.530 +- 0.115 conv | (1.20 +- 0.26)e-10 | not separated | - | B21 | RAR fit by the authors | none (paper value) | `deepseek_push/AGENTS_2026_12_21_DR4_SWING2/LRAR1_lensing_rar_audit/RESULT.md` |
| hunt R4, KiDS shape-only (M/L-free) | 0.337 conv | 0.279 conv | - | - | 0.300 dex; [0.169, 0.673] conv | KiDS-1000; a0 6.310e-11 | shape-only | `hunt_2026/h123_h125_the_ladder.py` | `h123_h125_the_ladder.out` lines 28, 111 |
| hunt KiDS dwarf lens stack (rejected rung, M/L lever 1.046) | 0.510 conv | 0.422 conv | - | - | 0.109 dex | KiDS-1000; a0 9.550e-11 | not M/L-free | as above | `h123_h125_the_ladder.out` line 32 |
| hunt KiDS colour bin, blue (rejected rung) | 0.472 conv | 0.391 conv | 0.052 dex | none stated | - | KiDS-1000; a0 8.840e-11 (red bin 2.83e-10) | not M/L-free | as above | `h123_h125_the_ladder.out` line 36 |
| hunt KiDS Sersic bin, disc (rejected rung) | 0.566 conv | 0.469 conv | 0.048 dex | none stated | - | KiDS-1000; a0 1.060e-10 (bulge bin 2.53e-10) | not M/L-free | as above | `h123_h125_the_ladder.out` line 37 |
| h111 KiDS, log M* 8.5-10.3 | 0.737 +- 0.114 conv | 0.610 +- 0.094 conv | 2.13e-11 | none stated | - | KiDS-1000; a0 1.380e-10 | as h111 | `hunt_2026/h111_h112_kids_ml_machine.py` | `h111_h112_kids_ml_machine.out` line 30 |
| h111 KiDS, log M* 10.3-10.6 | 1.066 +- 0.111 conv | 0.882 +- 0.091 conv | 2.07e-11 | none stated | - | KiDS-1000; a0 1.995e-10 | as h111 | as above | `h111_h112_kids_ml_machine.out` line 31 |

**Lensing representative, a note for LCK3.** Only W4-06 PRIMARY and KGD1 L1 state a systematic and have a committed script. Which one has the "smallest total error" depends on how the error is measured:
- **In kappa units:** W4-06 PRIMARY is smaller, 0.252 against roughly +0.52 / -0.34 for KGD1 L1.
- **As a fraction:** KGD1 L1 is smaller, 0.1792 dex (sigma_ln 0.41) against 48.5 %.

The two also use different B21 subsets: blue lenses in a low-g window, against all isolated lenses. The rule does not say which measure to use.
- W4-06's 68 % interval covers stat only.
- DeepSeek A51 found the lensing channel exactly degenerate with kappa, so it gives no value.

---

## Group 4. Clusters

**Representative by the frozen rule: the SHO32 ceiling (one-sided).**

| id | kappa can | kappa alt | error | data, N | assumptions | script | source |
|---|---|---|---|---|---|---|---|
| **SHO32 cluster ceiling** | **0 < kappa < 1.4-2.1** | **0 < kappa < 1.2-1.7** | central values 1.20-2.45 / 0.99-2.02. Lowest 2-sigma ceiling 1.41 / 1.17; with masses 20 % higher, 2.09 / 1.73 (medians 1.48 / 1.22 in `sho32.out`). | B18 X-COP, 12 clusters at R500; five have imputed stars | the law's shape assumed (not independent of it); reads `../../LCR1_looks_like_a_cluster/lcr1.json` | `closure_2026_12_21/SHO_shutoff_swing/SHO32_two_sided_bounds/sho32.py` | SHO32 `RESULT.md` lines 11, 41; `sho32.out` lines 56-58 |
| DeepSeek A51 clusters | 0.475 +- 0.052 conv | 0.3934 +- 0.0432 (printed kappa_P3) | a0 8.90017e-11 +- 9.76462e-12 (11.0 %) | DeepSeek cluster block | record's words: "circular in u ... upper bound on a0, not a measurement" | `a51_checks.py` | `a51.out` lines 79-80 |
| Z08 clusters (BTFR zero point, slope fixed at 1) | 6.083 conv | 5.034 conv | r +0.2713 +- 0.0064 velocity dex, stat only | 12 clusters | slope-fixed baryonic line | `deepseek_push/Z08_line_zero.py` | `deepseek_push/Z08_line_zero.out` lines 24-31 |
| Tian+2020 CLASH BCG (published) | 10.79 +- 0.59 conv | 8.93 +- 0.49 conv | (20.2 +- 1.1)e-10 | CLASH BCGs | RAR form, slope 0.51; BCG M* | v01 | `v01_determinations_table.out` line 22 |

CFF1 and LCR1 give no kappa. LCR1 feeds SHO32.

---

## Group 5. Other data sets with a stated error

A candidate for each data set by the same rule (smallest total error, systematic stated, committed script) is given after each block.

### 5a. MIGHTEE-HI (low redshift, z ~ 0.055 design mean)

| id | kappa can | kappa alt | error | data, N | assumptions | script | source |
|---|---|---|---|---|---|---|---|
| **CFG493 P2** | **0.444 +- 0.154** | **0.367 +- 0.128** | log a0 -10.081 +- 0.151 (includes the shared gas-scale floor 0.0385 dex) | 47 galaxies | nu_mono; H0 67.4 | `cfg493_kappa_combined.py` | `cfg493_kappa_combined.out` line 33 (log a0 printed -10.0807 +- 0.1511) |
| S3 rebuilt P2 (v3 AQUAL) | 0.491 conv [0.345, 0.699] | 0.407 conv | -10.0363 +- 0.1534 dex | as P2 | v3 AQUAL disc field | `s3_partB_kappa.py` | `s3_partB_kappa.out` line 27 |
| CFG309 rest-frame (K503; superseded by CFG493 P2, flux tie) | 0.700 | 0.580 | a0 1.311e-10, 68 % 1.273-1.418e-10, 95 % 1.206-1.669e-10; recipe half-width 0.128 dex | MIGHTEE catalogue widths | rest-frame widths | `campaign_fresh_gravity/CFG309_mightee_width_frame/cfg309_width_frame.py` | CFG309 `README.md`; register row K503 |
| CFG301 observed frame (superseded) | 0.559 conv | 0.462 conv | a0 1.046e-10, 68 % 1.012-1.145e-10; recipe half-width 0.143 dex | catalogue widths | observed frame | `campaign_fresh_gravity/CFG301_mightee_hi_catalogue_width_chain/cfg301_width_chain.py` | CFG301 `README.md` |
| DeepSeek G133 (quadratic RAR) | 0.985 +- 0.129 conv | 0.815 +- 0.107 conv | a0* 1.8433e-10 +- 2.420e-11, none stated beyond | 80 rings | quadratic RAR | `deepseek_push/G133_mightee_footing.py` | `deepseek_push/G133_mightee_footing.out` |
| Varasteanu+2025 (published) | 0.903 +- 0.069 | 0.747 | 1.69 +- 0.13 (e-10) | MIGHTEE-HI | authors' M/L | `paper_numbers.py` (conversion) | `paper_numbers.out` lines 85-89 |
| Varasteanu+2025, Upsilon_K 0.6 | 0.577 +- 0.048 | 0.477 | 1.08 +- 0.09 | MIGHTEE-HI | Upsilon_K 0.6 | as above | as above |
| Varasteanu+2026, whole sample (published) | 0.801 +- 0.027 | 0.663 | 1.50 +- 0.05 | MIGHTEE-HI + LADUMA | authors' M/L | as above; CFG279 reads it | `paper_numbers.out` lines 85-89; CFG279 `README.md` |
| Varasteanu+2025, no molecular gas (v2 file) | 1.100 conv | 0.911 conv | 0.080 (as printed) | MIGHTEE-HI | no H2 | v2 paper numbers | MNRAS v2 `paper_numbers.out` |

Candidate: **CFG493 P2**, the smallest total error with a systematic and a committed script. CFG309 is smaller but superseded.

### 5b. WALLABY DR2

| id | kappa can | kappa alt | error | data, N | assumptions | script | source |
|---|---|---|---|---|---|---|---|
| **CFG493 P3** | **0.266 +- 0.105** | **0.220 +- 0.087** | log a0 -10.3020 +- 0.1714 (a0 4.988e-11) | 46 galaxies, gas points | nu_mono; kernel and H0 switched (p43 method) | `cfg493_kappa_combined.py` | `cfg493_kappa_combined.out` line 35 |
| S3 rebuilt P3 (v3 AQUAL) | 0.426 conv [0.283, 0.641] | 0.353 conv | -10.0982 +- 0.1776 dex | as P3 | v3 AQUAL | `s3_partB_kappa.py` | `s3_partB_kappa.out` line 27 |
| sonnet p43 | 0.389 +- 0.091 conv | 0.322 +- 0.075 conv | a0 7.282e-11, +-23.3 % stat (68 % 5.978-9.378e-11) | 46 galaxies | gas points; H0 73 | `sonnet55_push/puzzle_32pi/p43_wallaby_gas_points.py` | `p43_wallaby_gas_points.out` line 3 |

Candidate: **CFG493 P3**.

### 5c. LITTLE THINGS

| id | kappa can | kappa alt | error | data | note | script | source |
|---|---|---|---|---|---|---|---|
| CFG442 LT route | 0.363 conv [0.174, 0.756] | 0.300 conv [0.144, 0.624] | -10.168 +- 0.318 dex | 7 galaxies, 126 points | report-only after its method control C2 FAILED | `cfg442_rung.py` | CFG442 `README.md` line 21 |
| sonnet p47 | 0.416 +- 0.170 conv | 0.345 +- 0.141 conv | a0 7.796e-11 +- 40.8 % (stat, galaxy bootstrap) | LITTLE THINGS | stat only | `sonnet55_push/puzzle_32pi/p47_little_things_a0.py` | `p47_little_things_a0.out` line 2 |

Register K053 (0.42) failed its overlap check. No clean candidate.

### 5d. ALFALFA

hunt R5, gas-dominated with all baryons: a0 5.820e-11 +- 0.250 dex, giving 0.311 conv [0.175, 0.553] / 0.257 conv.
- Sources: `h123_h125_the_ladder.out` line 112 and `h124_stellar_mass_free_a0.out`. The latter says "the number they give cannot be used"; the cut moves the answer by half a dex.
- No usable candidate.

### 5e. Wide binaries (Gaia)

| id | kappa can | kappa alt | error | data | assumptions | script | source |
|---|---|---|---|---|---|---|---|
| KGD1 W1 | 0.431 | 0.404 | [0.291, 0.638] / [0.283, 0.577]; content of the interval not split | REL-WB at 250 pc, gamma-hat against the bare law | as KGD1 (W1 passes through both footing predictions by construction, line 73) | `kgd1.py` | KGD1 `RESULT.md` line 20 |
| KGD1 W2 | 0.311 | 0.250 | [0.270, 0.357] / [0.214, 0.292] | DR4CS1 shell | as KGD1 | `kgd1.py` | KGD1 `RESULT.md` line 38 |
| WBY1 LAW-EFE transition | 0.695 conv (+0.057 / -0.027) | 0.577 conv (+0.028 / -0.022) | a0 1.3018e-10 (+1.06 / -0.50)e-11 canonical axis; 1.3051e-10 (+0.63 / -0.49)e-11 alt axis; Delta chi2 = 1 only; chi2 96.27/15 and 90.61/14; the planted-law twin recovers a0 14.5 % high | 27,418 ASX1 pairs, 16 y bins | EFE-saturated law shape; LAW-ISO unconstrained at the grid edge | `deepseek_push/AGENTS_2026_12_21_DR4_SWING9/WBY1_interpolation_shape_y/wby1.py` | WBY1 `RESULT.md` lines 18-22, 82-87 |

None of the three states a separate systematic. The candidate by the rule is open; KGD1 W1 is the only one with a closed two-footing interval from a graded lane.

### 5f. Dwarf spheroidals and Local Group

| id | kappa can | kappa alt | error | data | script | source |
|---|---|---|---|---|---|---|
| KGD1 D5 LG field | 0.656 | 0.545 | [0.441, 0.969] / [0.368, 0.804] | Local Group field dwarfs | `kgd1.py` | KGD1 `RESULT.md` line 37 |
| KGD1 D1 MW classical dSphs | 1.94 | 1.60 | [0.95, 2.0 open] / [0.78, 2.0 open] | RGD1 rule 6 | `kgd1.py` | KGD1 `RESULT.md` line 19 |
| KGD1 D4 bright M31 | 1.80 | 1.50 | [1.13, 2.0 open] / [0.95, 2.0 open] | M31 satellites | `kgd1.py` | KGD1 `RESULT.md` line 36 |
| KGD1 D3 MW ultra-faints | at the 2.0 edge | at the 2.0 edge | excludes both | MW ultra-faints | `kgd1.py` | KGD1 `RESULT.md` |
| CFG890 M1 free a0 | 3.205 conv (95 %: 2.03-5.13) | 2.652 conv (1.68-4.24) | a_d 6.0e-10, 95 % 3.8-9.6e-10; intrinsic scatter 0.448 left | 83 LVD dwarfs | `campaign_fresh_gravity/CFG890_dwarf_description_comparison/cfg890.py` | CFG890 `README.md` table, row M1 |
| Z08 dSph line | 3.690 conv | 3.053 conv | r +0.2170 +- 0.0434 velocity dex, stat only | 34 dSphs | `Z08_line_zero.py` | `Z08_line_zero.out` lines 24-31 |

KGD1 D2 (Coma ultra-diffuse galaxies) is NOT EVALUABLE.

### 5g. Early-type galaxies, groups and globular clusters (Z08 slope-fixed line; stat only)

Z08 fixes the slope of the baryonic line at 1 and fits one zero point per catalogue. The errors are statistical, in velocity dex. The a0 error in dex is 4 times the velocity error (conv).

| catalogue | N | r (velocity dex) | a0 (printed) | kappa can conv [68 %] | kappa alt conv |
|---|---|---|---|---|---|
| ATLAS3D | 258 | +0.0763 +- 0.0053 | 1.8913e-10 | 1.010 [0.962, 1.061] | 0.836 |
| GEMS groups | 36 | +0.0306 +- 0.0394 | 1.2413e-10 | 0.663 [0.461, 0.953] | 0.549 |
| globular clusters | 112 | +0.0366 +- 0.0217 | 1.3119e-10 | 0.701 [0.574, 0.856] | 0.580 |
| HI catalogue | 55 | +0.0192 +- 0.0202 | 1.1177e-10 | 0.597 [0.496, 0.719] | 0.494 |
| SPARC (Z08 subset) | 35 | -0.0447 +- 0.0131 | 6.2039e-11 | 0.331 [0.294, 0.374] | 0.274 |
| all 542 | 542 | - | 1.6978e-10 +- 1.1257e-11 (stat) | 0.907 +- 0.060 | 0.750 +- 0.050 |

Source: `deepseek_push/Z08_line_zero.out` lines 24-31 and 86; script `deepseek_push/Z08_line_zero.py`.

Strong lensing:
- DeepSeek A81 SLACS-only gives a minimum at kappa_P3 = 0.9786 (alt), with a Delta chi2 = 1 width of 0.3122 (range [0.686, 1.310]). That is 1.183 +- 0.377 can, conv.
- The same file says the lensing data are kappa-blind and that the IMF prior acts instead.
- Source: `deepseek_push/DS_FINAL_2026_10_21/A81_post_audit_synthesis/a81.out` lines 203-207; script `a81_checks.py`.

### 5h. Solar System

Register K064 gives a Cassini bound of kappa < 0.17 for the QUMOND class. It is a bound on one class, not a measurement (`kappa_attempts_register.csv`, row K064).

---

## Combinations that pool data sets (not one data set; listed so LCK3 does not count them twice)

| id | kappa can | kappa alt | pools | script | source |
|---|---|---|---|---|---|
| CFG493 combined (K502) | 0.4172 +- 0.0946 | 0.345 +- 0.078 | P1 SPARC + P2 MIGHTEE + P3 WALLABY, GLS weights 0.414 / 0.343 / 0.243; log a0 -10.1073 +- 0.0985 | `cfg493_kappa_combined.py` | `cfg493_kappa_combined.out` lines 47-51 |
| S3 v3 combined | 0.499 +- 0.116 | 0.413 +- 0.096 | rebuilt P1 + P2 + P3, log a0 -10.0296 +- 0.1012 (nu1 rebuilt-P3 variant: 0.450 +- 0.102 / 0.372 +- 0.084) | `s3_partB_kappa.py` | `s3_partB_kappa.out` lines 24-27 |
| FTG1 CFG493 + KDR4 | 0.5148 +- 0.0702 | 0.4281 +- 0.0580 | SPARC + MIGHTEE + WALLABY + Milky Way; log a0 -10.0159 +- 0.0592 | `ftg1.py` | FTG1 `RESULT.md` lines 50-64 |
| FTG1 PAPER43 pool | 0.444 conv [0.389, 0.508] | 0.368 conv | quadrature kernel, mixed H0; log a0 -10.0800 +- 0.0582 | `ftg1.py` | `ftg1.out` lines 35-54 |
| KGD1 combined (information) | 0.562 +- 0.055 | 0.471 +- 0.045 | S1 + L1 + M1 + W1 | `kgd1.py` | KGD1 `RESULT.md` line 21 |
| LAM1 GLS3 | 0.4619 +- 0.0531 | 0.382 +- 0.044 conv | three-way GLS | none committed | LAM1 `LAM1_DISCRIMINATOR.md` lines 25-31 |
| DeepSeek A71 / A72 / A81 joint | 0.4564 +- 0.0312 (A71/A72 kappa_DE); 0.456915 (A81) | 0.3777 +- 0.0258 stat (A71); 0.37765 +- 0.12069 total (A72); 0.378081 +- 0.025764 +- 0.118038 = +- 0.120817 (A81) | SPARC 171 + SLACS 70 + Treu 56 | `A81_post_audit_synthesis/a81_checks.py` (tracked) | `a71.out` line 264; `a72.out` line 6; A81 `VERDICT.md` line 7; `a81.out` lines 286, 360 |
| v01 ensemble of published values | median 1.106e-10, sd 12.2 % | - | BBS91, McG12, MLS16, Des23, ... | v01 | `v01_determinations_table.out` |

---

## The record's internal splits, as printed (for T-C)

**SHO23, inside and outside two disc lengths.** Whole sample, kappa canonical (SHO23 `RESULT.md` line 44):
- true disc field: 0.711 inside, 0.495 outside
- round relation: 0.550 inside, 0.526 outside

The ln a0 gap, inside minus outside, disc field: -0.025 (scatter 0.053) | +0.362 (line 42, as printed).

**SHO36, inside and outside 12 kpc** (SHO36 `RESULT.md` lines 31-34; 68 % in brackets):

| footing | range | RM-v | L1 | L2 |
|---|---|---|---|---|
| canonical | inside 12 kpc | 0.575 (0.449-0.719) | 0.783 (0.635-0.947) | 0.803 (0.651-0.974) |
| canonical | outside 12 kpc | 0.550 (0.459-0.654) | 0.623 (0.524-0.734) | 0.615 (0.518-0.726) |
| alt | inside 12 kpc | 0.478 (0.372-0.596) | 0.648 (0.526-0.784) | 0.665 (0.539-0.807) |
| alt | outside 12 kpc | 0.458 (0.380-0.542) | 0.515 (0.434-0.608) | 0.510 (0.429-0.601) |

On the inside-12-kpc envelope, canonical: 0.514 to 1.146 for L1 and 0.525 to 1.185 for L2 (line 36).

**SHO15, ladder and flow** (SHO15 `RESULT.md` line 84; kappa canonical):
- route A: ladder 0.567 (16 galaxies), Hubble flow 0.343 (23)
- route B: 0.569 and 0.524

Line 86 adds:
- quality 1 only: 0.563 (A) and 0.594 (B)
- no bulges: 0.499 and 0.488
- cuts of route A: 0.476 to 0.499
- LITTLE THINGS curves for three dwarfs: 0.500 against 0.499

SHO15 section 4 gives at H0 = 73: 0.512 / 0.424.

**SHO23 section 5, ladder and flow** (SHO23 `RESULT.md` lines 78-84):

| route | gap of ln a0 | chance by relabelling | kappa canonical, ladder and flow |
|---|---|---|---|
| (a) round | +0.478 +- 0.210 | 4.4 % | - |
| (a) disc | +0.468 +- 0.209 | 5.1 % | 0.587, 0.368 |
| (b) round | +0.081 +- 0.184 | 67 % | - |
| (b) disc | +0.188 +- 0.186 | 35 % | 0.535, 0.447 |

SHO23 at H0 73 gives 0.471 / 0.390. All one-sided effects give 0.561 (a) and 0.511 (b).

**Other ladder and flow splits of SPARC-family data, as printed:**
- CFG397: A all 30 galaxies log a0 -10.120 +- 0.071 (0.405 conv); B ladder 10, -9.953 +- 0.071 (0.595 conv); C flow 19, -10.180 +- 0.085 (0.353 conv). Source: CFG397 `README.md` lines 7-9.
- h102: ladder 9.078e-11 +- 0.104 dex (8 galaxies; 0.485 conv); flow 5.677e-11 +- 0.077 dex (15 galaxies; 0.303 conv). Source: `h102_gas_dominated_a0.out` lines 76-77.
- p46: TRGB/Cepheid 1.158e-10 +- 20.2 % (8 galaxies; 0.619 +- 0.125 conv); flow 6.970e-11 +- 18.3 % (11; 0.372 +- 0.068 conv). Source: `p46_gas_points_trgb.out` lines 1, 3.
- K368: TRGB 0.537. Register.

**MWA0 and A0V1 outer tracers:** see the excluded list. They use OCR1's Cepheid curve.

---

## Reuse: which rows share galaxies

- **SPARC.** Every row in Group 1 and the Z08 SPARC subset draw on the same SPARC galaxies. That covers:
  - SHO15, SHO23, SHO7
  - the K-rows, K558 A/B/C and CFG290
  - KT23, p03 / K004, v01, p41, p46, p50, p64
  - CFG397, CFG449, CFG442 (S0 and SR), CFG493 P1 and S3 P1
  - hunt 64, h94, h101, h102, h121, R1-R3, k01, k07
  - A0R1, AG4f, KGD1 S1 / S2
  - DeepSeek A14 and A51, LAM1, KR21
  - McGaugh+2016, Desmond 2023, FINAL16
- **SPARC subsets that overlap:**
  - SHO15 routes A and B share galaxies (stat correlation 0.37).
  - SHO23 (a) and (b) are the same galaxies as SHO15 A and B.
  - p64, CFG397 B and CFG449 S0 are the same 10 TRGB galaxies.
  - KGD1 S2 uses the same galaxies as S1.
  - CFG442 adds 7 LITTLE THINGS galaxies to the SPARC S0 + SR sample.
- **Milky Way.** KAP1 / KDR4, KGD1 M1, the FTG1 KDR4 row, MWS1 / MWS2 / MWH1, SHO36 and MWA0 D1 all use the same DR4 curve.
  - A0V1 SB1RR and SB1BHB add tracers to the SB1 curve.
  - OCR1C refits OCR1's Cepheids.
  - OORT1 uses DR4 stars in the local volume, a different observable.
- **Lensing.** W4-06, W4-10, KGD1 L1, CFG829, LRAR1 and the hunt KiDS rungs all read B21's KiDS-1000 tables. W4-06 and W4-10 blue are the same points. KGD1 L1r is CFG493's KiDS z 0.20 row.
- **MIGHTEE-HI.** CFG493 P2, S3 P2, CFG301, CFG309 and G133 share galaxies. The published Varasteanu values are the same survey.
- **WALLABY.** CFG493 P3, S3 P3 and p43 are the same 46 galaxies.
- **Pooled rows.** CFG493 combined, S3 combined, FTG1, KGD1 combined, LAM1 GLS3 and the DeepSeek A71 / A72 / A81 joint fits each pool rows already listed above.

---

## Kept out of the main tables: do-not-cite, withdrawn, superseded or flagged

| value | status | source |
|---|---|---|
| 0.551 +- 0.043 | superseded: mixed H0, bulge fixed. Its H0-consistent version is 0.58 +- 0.18 (K558-B). KAP1 quotes it only as "the record's 0.551". | `STANDING.md` lines 441-445; `README.md` lines 361-368; `RETRACTIONS.md` lines 446-455 |
| 0.465 +- 0.076 (K406) | superseded by 0.450 +- 0.073 (K558-A) | same; register K406 |
| 0.530146 +- 0.037425 (K11), and 0.53 +- 0.037 in OUT4 and k03 | superseded and forbidden; built from the two superseded inputs | `closure_2026_12_18/KR21_kappa_redteam_closure/KR21_REDTEAM_CLOSURE.md` lines 85-100; A0CMB and A0F1 forbidden lists |
| 0.529 +- 0.034 / 0.547 +- 0.034 | the combination over three determinations, retracted with its inputs | `RETRACTIONS.md` lines 452-453 |
| K483 0.530 | superseded | register K483 |
| K473 | WITHDRAWN (degenerate estimator) | register K473 |
| K054 p48 meta 0.44 | "never quote" | register K054 |
| hunt item 25, a0 = 1.14e-10 | WITHDRAWN; corrected to 9.04e-11 | `hunt_2026/WHAT_THE_HUNT_TAUGHT.md` lines 6-27 |
| hunt item 64, 0.512 +- 0.076 | superseded by 0.482 +- 0.081 (biased estimator, bootstrap without the coherent terms) | `h103_deep_tail_error_budget.out` lines 129, 162 |
| 0.505 (SHO11); 0.613 / 0.507 (SHO34); 0.756 / 0.626 (SHO19); 0.724 / 0.599 (horizon count); SHO8; Chae's 6.9 sigma | never cite | `closure_2026_12_21/SHO_shutoff_swing/SWING_SUMMARY.md` lines 69-74 |
| 0.59 +- 0.12 (the criteria's earlier figure), K099 0.59 | "no file on record derives it" (SHO15). K099 itself gives about 12 %. | SHO15 `RESULT.md` lines 46-48; register K099 |
| K504 CFG397 0.59, K505 CFG449 0.46 | NOT ESTABLISHED (rows kept in 1b with that word) | register |
| K056 CF4 0.63 | post-hoc cut | register K056 |
| K053 LITTLE THINGS 0.42 | overlap check FAILED | register K053 |
| MWA0 D2, 41 bins + tracers: 0.6125 +- 0.0554 / 0.5075 +- 0.0459 (envelope 0.4775-0.6675 / 0.3975-0.5525) | uses OCR1's Cepheid curve, which OCR1C found contaminated (991 Andromeda / Triangulum stars; the 8-9 kpc bin falls from 240.28 to about 227 km/s). Its a0 sigma is printed as (1.1466 +- 0.0104)e-10, while A0V1 prints +- 0.1037e-10. | MWA0 `RESULT.md` lines 26-27; `closure_2026_12_21/OCR1C_corrected_parallax_gate/RESULT.md` |
| A0V1 CEP 0.9285 +- 0.1033 / 0.7690 +- 0.1190; CEPRR 0.6075 +- 0.0665 / 0.5035 +- 0.0551; G12R1 twelve curves 0.613-0.971 | built on OCR1's contaminated Cepheid curve (OCR1C refits are in Group 2) | A0V1 `RESULT.md` lines 37-39 |
| hunt R6 Leisman almost-dark (3.110e-11 +- 0.130 dex), R7 Lelli tidal dwarfs (1.734e-11 +- 0.170 dex) | labelled non-measurements by the hunt | `h123_h125_the_ladder.out` lines 103-113 |
| hunt h105 SPARC BTFR all, 9.818e-11 +- 0.0289 dex (0.524 conv) | rejected rung (not M/L-free) | `h105_btfr_a0_meter.out` line 36; `h123_h125_the_ladder.out` |
| KGD1 W2 / DR4CS1 shell | kept in 5e; KGD1 flags it as excluding both footings | KGD1 `RESULT.md` line 38 |

## Found, but not a z ~ 0 measurement of the coupling

- **LAW1:** a state exponent kappa = 4 ln10 beta. No a0.
- **RHOC_WILD1:** 0.46049 +- 0.01557, from a new cosmological bridge premise.
- **A0CMB:** a CMB-implied a0 of 9.71e-11. The joint 0.5186 +- 0.0068 is marked "INFORMATION: the CMB dominates".
- **KAPPA_TWOFLUID:** "0.5000 +- 0.0015 SPARC deep slope". This is a slope, not a coupling fit.
- **FINAL-17:** 0.460659 +- 0.004435, from cosmology only.
- **DR4RC1:** its kappa is a different quantity.
- **KAP1 (11-12, new routes):** R2's 0.52 is labelled NUMEROLOGY and kept "so that nobody later cites it as a derivation". Source: `closure_2026_11_12/KAP1_kappa_new_routes/RESULT.md`.
- **CFG829:** amplitudes A at fixed a0, not kappa. Blue 1.016 +- 0.086 (alt 0.928 +- 0.078), red 1.587 +- 0.076, all isolated 1.439 +- 0.050, isolated dwarf lenses 1.397 +- 0.174. W4-06 is its kappa refit (W4-06 K4: half of A^2 = 0.517).
- **K836 KU2 (MaNGA):** relative only (universality D +0.023 +- 0.023; a0 equal to 7.5 +- 7 %). No absolute a0.
- **DeepSeek A14 K7:** the footing-times-density table, 0.4615-0.6046 "with NO data at all".
- **LCDM_FRIED_CHICKEN recipe 22:** mock fits, not data.
- **sonnet p42:** a0(n=1) 9.497e-11 / 8.995e-11 / 8.541e-11 at Upsilon 0.3 / 0.5 / 0.7. No error on a0.
- **sonnet p44:** pooled 8.998e-11 with s/sqrt(N) 0.139. This is the p46 sample again.
- **k_exact outer shape:** rms minimum at 1.122e-10. No error.
- **SHO38:** step 3 is code and a sealed test only; there is no fit to real speeds yet.

## Searched; nothing usable found (no kappa or z ~ 0 a0 with a stated error)

- **Recent Milky Way and cluster lanes:**
  - MCC1 (Monari Cepheid curve): velocity labels only.
  - LIP1, LIP2 (Li et al. isolated lenses): no a0 fit.
  - LCR1, CFF1: no kappa.
  - CEH1, GDL1, SUN1, ARX1, RHOC1, RHOC2, HSX1.
- **Milky Way lanes:**
  - OCR1 and OCR1B: OCR1's a0 work is in A0V1 and MWA0.
  - MWD1, MWR1: grep for kappa or a0 with +- found nothing.
  - MWB1 is the scorer behind KAP1.
- **Wide binaries:** register K196 and K414 (wide-binary routes) carry no values.
- **Mistele:** only literature mentions. LRAR1 refits M24 and B21 tables without an error (best-fit a0 1.229e-10 to 1.926e-10).
- **DESI lensing:** CFG315 and CFG316 have no a0 with an error.
- **Lensing READMEs:** a grep of every lensing or KiDS README for "a0 = ... +-" found only a high-z chart README, which is left out.
- **DR4 lanes after 12-21 OCR1C:** no further kappa fit found.
