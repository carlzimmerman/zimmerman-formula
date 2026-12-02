# DR4BT1 result: does the DR4 wide-binary excess follow acceleration or astrometric quality?

POST HOC, INFORMATION ONLY. Statistical errors only. No registered label changes (UNDECIDED stays on both footings). Nothing here
says the data confirm, support or rule out a theory; the numbers are measurements and distances. kappa = 1/2 FITTED. Footings
never pooled. Rule 6 stays ADOPTED. Adopts nothing.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (2ab6aec291). Code: `bt1_run.py` (data, mocks, permutations, matching,
ladder), `bt1_aggregate.py` (tables, checks, twins, words), `bt1_posthoc.py` (departures D1, D2, after the result). Outputs:
`bt1_results.json` / `.out`, `bt1_posthoc.json` / `.out`. Scratch (git-ignored): `real_research/data/widebinaries/dr4_extract_bulk/bt1/`.
Machinery imported unchanged from DR4NZ1, DR4HC1, DP8 and ARA5. The full run takes about 3.5 minutes on 3 processes.
A smoke run (6 mocks) printed B1 slopes before the full run; the criteria were already committed.

## Word (frozen rule, per footing)

| footing | word | z_A (acceleration at fixed RUWE) | z_Q (RUWE at fixed acceleration) | d_A (bare law minus measured) | cleanest-third r_b pull |
|---|---|---|---|---|---|
| canonical | **NO WORD (twin T2m failed)**; the rule alone gives `BOTH` | +2.87 | +4.56 | +2.50 | +0.68 |
| alt | **NO WORD (twin T2m failed)**; the rule alone gives `BOTH` | +2.87 | +4.56 | +3.70 | +0.68 |

The gate failed on one twin seed: T2m (a pure 1.10 velocity factor on the top RUWE third) returned z_A +2.40 against the pass line
|z_A| < 2. Departure D1 (post result) repeated it on 20 more seeds: mean z_A -0.48 (SD 0.99), mean z_Q +4.65, pass line met in 18 of
20. The frozen seed was a 2.4-sigma draw of one mock, so the estimator itself is not biased. The word stays as frozen.

## B1: the 3 x 3 table (Delta = measured minus Newton + noise, weighted mean r_b)

a = 0 is the highest-acceleration third (gN > 7.84 a0 canonical, 6.50 a0 alt), a = 2 the lowest (gN < 2.37 / 1.96 a0). q = 0 is
the cleanest RUWE_max third (R <= 1.0127), q = 2 the top (R > 1.0386). The measured cells are the same on both footings.

| a | q | n | measured | N + noise | Delta (pull) | bare-law excess can / alt | companion template |
|---|---|---|---|---|---|---|---|
| 0 | 0 | 809 | -0.027 +- 0.024 | +0.002 | -0.029 (-1.2) | +0.039 / +0.050 | -0.003 |
| 0 | 1 | 801 | +0.037 +- 0.022 | -0.000 | +0.038 (+1.7) | +0.041 / +0.052 | +0.005 |
| 0 | 2 | 862 | +0.039 +- 0.032 | +0.003 | +0.036 (+1.1) | +0.041 / +0.052 | +0.089 |
| 1 | 0 | 813 | +0.014 +- 0.029 | +0.003 | +0.012 (+0.4) | +0.100 / +0.122 | +0.008 |
| 1 | 1 | 837 | +0.008 +- 0.020 | +0.004 | +0.004 (+0.2) | +0.098 / +0.119 | -0.006 |
| 1 | 2 | 822 | +0.118 +- 0.025 | +0.004 | +0.114 (+4.5) | +0.104 / +0.128 | +0.193 |
| 2 | 0 | 850 | +0.050 +- 0.022 | +0.006 | +0.044 (+2.0) | +0.152 / +0.187 | -0.005 |
| 2 | 1 | 834 | +0.020 +- 0.027 | +0.003 | +0.017 (+0.6) | +0.155 / +0.192 | +0.002 |
| 2 | 2 | 788 | +0.201 +- 0.033 | +0.002 | +0.200 (+6.1) | +0.152 / +0.189 | +0.413 |

Weighted fit Delta = c0 + b_A a + b_Q q (chi2 17.5 for 6 dof):

| | b_A (per tercile toward low acceleration) | b_Q (per tercile toward high RUWE) |
|---|---|---|
| measured | **+0.030 +- 0.011 (+2.87 sigma)** | **+0.050 +- 0.011 (+4.56 sigma)** |
| bare law, canonical | +0.056 (measured 2.50 sigma below) | +0.002 (measured 4.42 sigma above) |
| bare law, alt | +0.069 (measured 3.70 sigma below) | +0.002 (measured 4.35 sigma above) |
| bare law + noise mocks, can / alt | +0.059 / +0.072 | +0.001 / +0.001 |
| companion template (0.15 km/s per axis on every top-third pair) | +0.037 (measured 0.70 sigma below) | +0.105 (measured 5.0 sigma below) |

An added velocity of fixed size also makes an acceleration slope, because it matters more where the orbital velocity is small: the
companion template's b_A (+0.037) is close to the measured one. Its b_Q is twice the measured one, so 0.15 km/s on every top-third
pair is too much; the size was frozen, not tuned.

Departure D2 (post result): the acceleration slope inside each RUWE third separately.

| RUWE third | b_A measured | bare law can / alt | companion template |
|---|---|---|---|
| q = 0 (cleanest) | +0.037 +- 0.016 (+2.27 sigma) | +0.056 / +0.068 (measured 1.21 / 1.98 sigma below) | -0.001 |
| q = 1 | -0.012 +- 0.017 (-0.70 sigma) | +0.057 / +0.069 (3.97 / 4.69 sigma below) | -0.002 |
| q = 2 (top) | +0.082 +- 0.023 (+3.56 sigma) | +0.056 / +0.069 (1.13 / 0.56 sigma above) | +0.161 |

## B2 / B3: the cleanest and the top RUWE thirds

| sub-sample | n | weighted r_b | N + noise | Delta (sigma) | bare-law r_b excess can / alt |
|---|---|---|---|---|---|
| cleanest third (q = 0) | 2472 | +0.0120 +- 0.0149 | +0.0018 | +0.010 (+0.68) | +0.099 / +0.123 |
| strict (q = 0 and not over-luminous) | 1926 | +0.0123 +- 0.0159 | +0.0026 | +0.010 (+0.61) | +0.115 / +0.142 |
| top third (q = 2) | 2472 | +0.1134 +- 0.0180 | +0.0036 | +0.110 (+6.06) | +0.095 / +0.118 |
| all | 7416 | +0.0438 +- 0.0092 | +0.0026 | +0.041 (+4.44) | +0.093 / +0.115 |

Measured minus (Newton + noise + bare-law excess): cleanest third -5.98 / -7.58 sigma; strict -6.58 / -8.27; top third +0.81 / -0.45;
all -5.62 / -7.98 (can / alt).

Seven bins, cleanest third: -0.033 +0.029 +0.050 +0.066 -0.022 -0.030 +0.087 (errors 0.027 to 0.137); Newton + noise +0.000 to +0.010;
bare law +0.042 +0.086 +0.133 +0.151 +0.154 +0.150 +0.159 canonical. By acceleration third (high to low gN): -0.027 +- 0.024,
+0.014 +- 0.029, +0.050 +- 0.022; bare law +0.039, +0.100, +0.152 (canonical). Top third: +0.039, +0.118, +0.201; bare law +0.041,
+0.104, +0.152. Every bin of every sub-sample is in `bt1_results.out`.

gamma through the frozen fit (NZ1's rebuilt model, `nz.gfit`), with distances:

| sub-sample | footing | gamma +- sigma_fit | Newton + noise | from Newton | bare law + noise | from bare law | from pooled (nested / sigma_fit alone) |
|---|---|---|---|---|---|---|---|
| cleanest third | canonical | **1.065 +- 0.065** | 1.004 | +0.94 | 1.196 | -1.97 | -1.63 / -1.12 |
| cleanest third | alt | **1.0775 +- 0.059** | 1.002 | +1.28 | 1.246 | -2.76 | -2.43 / -1.36 |
| strict | canonical | 1.1025 +- 0.085 | 1.006 | +1.13 | 1.210 | -1.24 | -0.50 / -0.41 |
| strict | alt | 1.0325 +- 0.070 | 1.004 | +0.40 | 1.253 | -3.05 | -2.49 / -1.79 |
| top third | canonical | 1.345 +- 0.085 | 1.001 | +4.03 | 1.253 | +1.04 | +2.94 / +2.44 |
| top third | alt | 1.255 +- 0.091 | 1.002 | +2.76 | 1.288 | -0.35 | +1.26 / +1.07 |
| all | canonical | 1.1375 +- 0.044 | 1.004 | +3.03 | 1.201 | -1.40 | - |
| all | alt | 1.1525 +- 0.046 | 1.002 | +3.24 | 1.243 | -1.88 | - |

In plain words: in the cleanest third the excess is +0.010 +- 0.015 in r_b (0.7 sigma above Newton + noise) and gamma is 1.065 /
1.078 (0.9 / 1.3 sigma above Newton + noise, 2.0 / 2.8 sigma below the bare law + noise, 1.6 / 2.4 sigma below the pooled value with
the nested error). That is not an excess of 2 sigma. In r_b the cleanest third sits 6.0 / 7.6 sigma below the bare law's prediction for
those pairs. In the top third the excess is +0.110 +- 0.018 (6.1 sigma), and its level sits within 1.1 sigma of the bare law's.

## B4: permutation nulls (500 each)

- RUWE shuffled within acceleration thirds: measured b_Q +0.050; null +0.000 +- 0.013; 0 of 500 at or above, p = 0.002 (the floor).
- Acceleration shuffled within RUWE thirds: measured b_A +0.030; null +0.000 +- 0.012; 1 of 500 at or above, p = 0.004.

## B5: what RUWE_max tracks

Spearman with RUWE_max: total mass -0.071, fainter-star G -0.019, redder colour +0.123, distance -0.138, separation -0.054,
acceleration +0.029. All are weak. Matched comparison (quartiles of log s x quartiles of log Mt, equal counts drawn from the bottom and
top RUWE thirds in each cell, seeds 7-16): matched medians agree (log10 gN/a0 0.665 / 0.664, s 4.05 / 4.01 kAU, Mt 1.240 / 1.242 at
seed 7). DD (top minus bottom) +0.101 to +0.115 on every seed, mean +0.108, mean +4.6 sigma. The RUWE difference survives matching in
acceleration, separation and mass.

## B6: the two ladder facts, computed (R = 32 mock skies; shift of gamma, mean +- realisation SD)

| reading | footing | V1: R_chance < 0.001 (measured +0.0825 / +0.0600) | V3: NSS-off (measured seed mean +0.0018 / +0.0053) | both reproduced |
|---|---|---|---|---|
| boost (bare law + noise) | canonical | +0.029 +- 0.037 (measured at +1.47 SD) | +0.002 +- 0.063 (+0.00) | yes |
| boost | alt | +0.041 +- 0.032 (+0.59) | +0.004 +- 0.067 (+0.01) | yes |
| companion (HC1 best: 0.10 km/s, random 50 %) | canonical | -0.010 +- 0.031 (+2.98) | +0.003 +- 0.072 (-0.02) | no (V1) |
| companion | alt | -0.008 +- 0.022 (+3.09) | +0.009 +- 0.062 (-0.05) | no (V1) |
| Newton + noise (information) | can / alt | +0.003 +- 0.029 (+2.78) / +0.013 +- 0.023 (+2.11) | +0.000 / +0.003 | no |

This lane's fit path on the data gives V1 +0.0875 / +0.0650 and V3 single-seed -0.0175 / -0.0325 (the registered single seed is
-0.0325 / -0.0300). The boost reading reproduces both facts. The companion template, as frozen, misses the V1 rise at 3.0 / 3.1 SD.
It puts companions at random, so the stricter chance-alignment cut does not remove them preferentially. The V3 fact separates nothing,
because the realisation SD of that shift is 0.05 to 0.07 under every reading.

## Checks and twins

- K1 seven r_b reproduced to 4 decimals: PASS. K2 sub-sample estimator equals the registered call on the full sample (ratios and
  errors exactly), and the bare-law route equals ARA5's M1_ArmA r_b (difference 0): PASS. K3 cleanest third +0.0120 +- 0.0149,
  Delta +0.0102, equal to HC1's: PASS. K4 boosted-mock identity with HC1's mock at boost 1: PASS.
- T1 (bare law + noise, canonical): z_A +4.94, z_Q +0.83: PASS (D1: 19 of 20 seeds pass, mean z_A +5.1).
- T2m (1.10 on the top third): z_A +2.40, z_Q +3.76: FAIL as frozen (D1: 18 of 20 seeds pass, mean z_A -0.48).
- T2 (0.15 km/s per axis on the top third, information): z_A +5.00, z_Q +9.70. The pass line |z_A| < 2 is not met. As the criteria
  said in advance, an added velocity of fixed size projects onto the acceleration slope.

## The boost reading's best case

The excess rises toward low acceleration at fixed RUWE (b_A +0.030 +- 0.011, 2.9 sigma; permutation p = 0.004). The rise is also
present inside the cleanest RUWE third alone (D2: +0.037 +- 0.016, 2.3 sigma, within 1.2 / 2.0 sigma of the bare law's slope). The
lowest-acceleration cell of the cleanest third is +0.044 +- 0.022 (2.0 sigma). The cleanest third's gamma is still 1.065 / 1.078,
above Newton + noise. The tighter chance-alignment cut raising gamma is reproduced by the bare law's template (within 1.5 / 0.6 SD)
and not by the frozen companion template. The top RUWE third, which carries most of the excess, matches the bare law's level within
about 1 sigma. Companions that leave no mark on RUWE, or a RUWE scale driven by colour and distance, could hide a law-like component
in every third.

## The contamination reading's best case

At fixed acceleration the excess grows with RUWE (b_Q +0.050 +- 0.011, 4.6 sigma; permutation p = 0.002). It survives matching in
separation, mass and acceleration (DD +0.108, +4.6 sigma, on all ten seeds). The bare law predicts no RUWE slope (+0.002). In the
cleanest third the excess is +0.010 +- 0.015 (0.7 sigma), 6.0 / 7.6 sigma below the bare law's prediction for the same pairs. Its
level in the low-acceleration cell (+0.044) is a third of the law's +0.152. The middle RUWE third has no acceleration slope
(-0.012 +- 0.017, 4.0 / 4.7 sigma below the bare law's). The measured acceleration slope is 2.5 / 3.7 sigma below the bare law's and
0.7 sigma from what a fixed-size companion velocity on the top third produces. In the top third the slope is +0.082, which is where
an added velocity puts it.

## What this test cannot decide

- A law keyed to stellar mass, luminosity or colour rather than acceleration (RUWE correlates with colour +0.12 and distance -0.14).
- Companions that leave no mark on RUWE (wide orbits, faint companions, periods long against the baseline). These would raise every
  RUWE third and could carry the cleanest third's small residual and its slope.
- RUWE responding to calibration residuals in colour or magnitude rather than to companions.
- A law plus contamination together: the 9 cells cannot separate a smaller law component from a companion component, since both make
  a positive acceleration slope. The linear fit has chi2 17.5 for 6 dof, and the pattern is not additive: the acceleration rise sits
  mostly in the top RUWE third.
- The companion templates use one fixed velocity size (0.15 or 0.10 km/s) placed at random or on a whole third. No companion mass or
  period distribution was drawn, so the companion side of B1 and B6 is a template, not a population model.
- Gamma on thirds carries sigma_fit 0.06 to 0.09; mocks are not re-selected by the catalogue cuts (as in NZ1 / HC1).

## What was not done

- No other bare-law forms (screened M3a, isotropic M2) were run through the cells; ARA5's M1_ArmA alone is the bare law here.
- The companion amplitude was not scanned to match b_Q; the V1 rung was not modelled with companions tied to R_chance.
- Nothing was pushed.
