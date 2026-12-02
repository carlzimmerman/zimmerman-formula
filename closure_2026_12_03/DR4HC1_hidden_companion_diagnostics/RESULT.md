# DR4HC1 result: does the DR4 wide-binary excess behave like contamination by unseen close companions?

POST HOC, INFORMATION ONLY. Statistical errors only. No registered label changes (the registered label stays UNDECIDED on both
footings). Nothing here says the data confirm, support or rule out a theory of gravity. kappa = 1/2 FITTED. Footings never pooled.
Adopts nothing.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (683859cccc). Code: `hc1_run.py` (data, R = 64 Newton + noise mocks with
DR4NZ1's machinery imported unchanged, H8 grid at R = 32), `hc1_aggregate.py` (statistics, checks, twins, word), `hc1_crosstab.py`
(departure X1, post result). Outputs: `hc1_results.json` / `.out`, `hc1_crosstab.out`. Scratch (git-ignored):
`real_research/data/widebinaries/dr4_extract_bulk/hc1/`. The full run takes under a minute on 3 processes.

## Word (frozen rule; one, r_b-based, footing-free)

**MIXED.** H1 +2.44 sigma and H2 +4.24 sigma show the excess larger where companions predict it; H3 +0.93 sigma and H5 +0.52 sigma
do not reach 2 sigma; the H4 positive control responds (+2.87 sigma); and no H8 setting reproduces the seven bins, the mass
difference and the eta trend at once. The rule's `CONTAMINATION-LIKE` needs both the two 2-sigma splits (met) and one H8 setting
(not met).

## Checks and twins

- K1: the registered seven r_b reproduced to four decimals. PASS.
- K2: every catalogue star (14,832) found in stage_A exactly once; no missing correlation entry. PASS.
- K3: the sub-sample estimator with the all-true mask returns the full r_b exactly, and gamma 1.1375 / 1.1525 (NZ1's rebuilt-model
  refit). PASS.
- Extra identities: this lane's orbit pool (with its line-of-sight velocity added) equals NZ1's array for array; its mock equals
  NZ1's `mock_observables` f1.0 bit for bit; the bootstrap-free mock r_b equals DP8's ratio. PASS.
- T1 (H1 flag shuffled, seed 11): DD -0.74 sigma. PASS. Over 20 shuffles 1 lies beyond 2 sigma (+3.17).
- T2 (0.2 km/s planted on the H1-flagged mock pairs): group difference +0.352 = +16.0 data sigma. PASS.

## Per test (DD = (measured - predicted)_A - (measured - predicted)_B, weighted mean r_b; prediction = Newton + Gaia noise)

| test | A / B | n A / B | meas - pred A | meas - pred B | DD (sigma) |
|---|---|---|---|---|---|
| H1 over-luminous (>= 0.35 mag above the ridge) | flagged / not | 1818 / 5510 | +0.082 +- 0.019 | +0.028 +- 0.011 | +0.054 +- 0.022 (+2.44) |
| H2 RUWE_max tercile (edges 1.0127, 1.0386) | top / bottom | 2472 / 2472 | +0.110 +- 0.018 | +0.010 +- 0.015 | +0.100 +- 0.024 (+4.24) |
| H3 ipd_frac_multi_peak | >= 1 / both 0 | 386 / 7030 | +0.081 +- 0.040 | +0.042 +- 0.010 | +0.039 +- 0.042 (+0.93) |
| H4 NSS-removed pairs (positive control) | removed / registered | 560 / 7416 | +0.139 +- 0.032 | +0.041 +- 0.009 | +0.097 +- 0.034 (+2.87) |
| H5 distance (median split) | farther / nearer | 3708 / 3708 | +0.050 +- 0.014 | +0.040 +- 0.014 | +0.010 +- 0.020 (+0.52) |
| mass halves (NZ1) | low / high | 3708 / 3708 | +0.073 +- 0.014 | +0.013 +- 0.012 | +0.060 +- 0.019 (+3.21) |
| H7 cell-matched mass (seed 7) | low / high | 1915 / 1915 | +0.053 +- 0.018 | -0.002 +- 0.019 | +0.055 +- 0.026 (+2.10) |
| H7 seeds 7-16 | | | | | +2.04 to +3.69 (mean +2.91) |
| H7b inside the low half | both bp_rp >= 1.8 / not both | 2114 / 1594 | +0.099 +- 0.016 | +0.021 +- 0.016 | +0.078 +- 0.023 (+3.39) |
| eta terciles (NZ1 D1) | top / bottom | 2472 / 2472 | +0.114 +- 0.016 | -0.001 +- 0.014 | +0.115 +- 0.021 (+5.41) |

Seven bins of every sub-sample, measured and predicted, are in `hc1_results.out`. No pair has a NULL RUWE or a NULL
ipd_frac_multi_peak in this catalogue (both NULL groups are empty). The largest ipd_frac_multi_peak in the catalogue is 2. H1
excludes 88 pairs (no colour or outside the ridge's colour range -0.15 to 3.25).

gamma per footing through the frozen fit (data | Newton + noise; information):

| sub-sample | canonical | alt |
|---|---|---|
| all | 1.1375 +- 0.044 / 1.0043 | 1.1525 +- 0.046 / 1.0024 |
| H1 flagged / not | 1.1875 / 1.1375 (diff of excesses +0.05 +- 0.10) | 1.1850 / 1.1375 (+0.04 +- 0.11) |
| H2 top / bottom RUWE | 1.3450 / 1.0650 (+0.28 +- 0.11, +2.6 s) | 1.2550 / 1.0775 (+0.18 +- 0.11, +1.6 s) |
| H3 >= 1 / both 0 | 1.1325 (+- 0.30) / 1.1200 | 0.9700 (+- 0.30) / 1.1425 |
| H4 removed pairs | 1.0025 +- 0.18 (pred 1.052) | 1.4975 +- 0.16 (pred 1.062) |
| H5 farther / nearer | 1.0600 / 1.1925 (-1.7 s) | 1.1175 / 1.1550 (-0.7 s) |
| mass low / high | 1.1950 / 1.0375 | 1.1850 / 1.0775 |
| H7 matched low / high (seed 7) | 1.2775 / 1.1125 | 1.1825 / 1.1650 |
| H7b both M / not | 1.1675 / 1.3125 | 1.0775 / 1.2125 |

The gamma differences are mostly within 2 sigma_fit; the sub-sample fits are noisy (the H3 and H4 fits sit near grid edges).

H4 count: the NSS-off rung minus the catalogue is 560 pairs, not the 493 = 7,909 - 7,416 the brief expected, because 67 catalogue
pairs are absent from the rung (the rung differs from the catalogue in more than cut 12). 482 of the 560 have a component in one of
the `nss_ids` files; on those alone DD = +0.150 +- 0.037 (+4.10 sigma). Also noticed: 222 registered catalogue pairs have a
component in some `nss_ids` file (the files hold more tables than cut 12 uses, or a table is matched differently); not pursued.

**H6 (RVs, 4,784 pairs with both).** Low half (1,883 pairs): robust width of z 0.995 (pred 1.007), fraction |z| > 3 0.0000 against
0.0029 predicted (-2.4 sigma). High half (2,901): width 1.079 (pred 1.070), fraction 0.0172 against 0.0090 (+4.7 sigma).
Low-minus-high excess -0.011 +- 0.002 (-5.2 sigma): the large RV differences sit in the HIGH-mass half, the opposite of what an
excess of companions in the low half predicts. Power is very unequal: the low half's median RV error is 4.1 km/s against a median
v_circ of 0.45 km/s (median |dRV| / v_circ 5.6), so it sees only companions that induce more than about 12 km/s; the high half's
error is 1.3 km/s. Gravitational-redshift and convective-shift differences and RVS zero-point trends with colour are not modelled.

**H8 (added isotropic velocity, per-axis sigma_extra, random fraction f).** No setting fits all three patterns. Baseline (none):
chi2_7 24.7, low-high +3.21 sigma, eta chi2_3 51.6. The best by summed chi2 is sigma_extra 0.10 km/s on f = 0.5: seven bins
chi2 3.6 (p 0.82), weighted mean +0.050 (measured +0.044), low-high predicted +0.025 against +0.063 measured (+2.04 sigma, just
outside), eta terciles predicted +0.033 / +0.059 / +0.074 against measured +0.000 / +0.029 / +0.117 (chi2_3 15.5, p 0.0014); its
gamma 1.143 / 1.142. Settings that fit the bins (0.05/1.0, 0.10/0.2, 0.10/0.5, 0.15/0.2, 0.20/0.2) all fail the eta pattern: an
added velocity of fixed size raises the lowest-eta tercile, where the data show nothing, and gives too shallow a rise. In plain
terms 0.1 km/s per axis on half the pairs is the reflex motion of, for example, a 0.1 Msun companion a few hundred to a thousand
AU from a 0.5 Msun star (periods of centuries, long against the DR4 baseline). Not adopted.

## Departure X1 (post result, information only): are H1 and H2 the mass split seen again?

`hc1_crosstab.out`, data side only (every frozen prediction lies between -0.002 and +0.005).

- RUWE terciles hold almost the same mass mix (low-mass fraction 0.48 / 0.49 / 0.53), G and eta. RUWE x mass half: low half
  +0.061 / +0.050 / +0.144, high half -0.023 / -0.005 / +0.087 (errors 0.019-0.025). The RUWE rise appears in BOTH mass halves, and
  the mass difference appears at every RUWE tercile: the two signals are roughly independent.
- RUWE x eta: within each eta tercile the top RUWE tercile is higher (eta t1: +0.039 vs -0.029; eta t3: +0.210 vs +0.049).
- H1 x mass half: low half flagged +0.211 +- 0.033 (n 661) vs unflagged +0.050 +- 0.015; high half flagged +0.004 +- 0.023
  (n 1157) vs unflagged +0.013 +- 0.017. The over-luminosity signal is entirely inside the low-mass half. Over-luminous M dwarfs
  can be unresolved binaries or young stars; the builder's photometric mass also rises for an over-luminous star, which lowers
  vtilde, so this flag works against the excess through the mass estimate.

## Reading (no theory of gravity is judged here)

The excess follows RUWE strongly and over-luminosity inside the low-mass half, the way unresolved companions would act, and the
pairs that the multiple-star cut removed carry a large excess through the same estimators. It does not follow distance or
ipd_frac_multi_peak at 2 sigma, the RVs show no excess of large differences in the low-mass half (at low power), and no single
added-velocity population reproduces the bins, the mass split and the eta trend together: the eta trend is steeper than a
fixed-size velocity gives, with nothing in the lowest-eta tercile. Hence MIXED.

## What these tests cannot do

They cannot detect companions that leave no mark in photometry, RUWE, the image parameters, the multiple-star tables or the RVs.
A law of gravity that depended on stellar mass or luminosity would not be excluded by them. RUWE itself also responds to things
other than companions (colour and magnitude calibration residuals), which these splits do not separate.

## What was not done

- Mocks are not re-selected by the catalogue cuts (as in NZ1).
- H6's prediction has no gravitational redshift, convective shift or RV zero-point term.
- H8 adds the velocity to every chosen pair at the same per-axis size; distributions of companion mass and period were not drawn.
- The 222 catalogue pairs with an `nss_ids` entry and the 67 catalogue pairs missing from the NSS-off rung were not followed up.
- Nothing was pushed.
