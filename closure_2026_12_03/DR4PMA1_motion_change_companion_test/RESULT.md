# DR4PMA1 result: does the DR4 wide-binary excess follow the change of proper motion between Gaia DR3 and DR4?

POST HOC, INFORMATION ONLY. Statistical errors only. No registered label changes (the registered label stays UNDECIDED on both
footings). Nothing here says the data confirm, support or rule out a theory of gravity. kappa = 1/2 FITTED. Footings never pooled.
Adopts nothing.

Criteria: `FROZEN_CRITERIA.md`, committed alone first (c54187686a). Code: `pma1_build.py` (steps 1-3), `pma1_sensitivity.py`
(step 7), `pma1_run.py` (steps 4-5, R = 64 Newton + noise mocks through DR4HC1 / DR4NZ1 machinery imported unchanged),
`pma1_aggregate.py` (statistics, twins, words). Outputs: `pma1_build.out` / `.json`, `pma1_sensitivity.out` / `.json`,
`pma1_results.out` / `.json`. Scratch (git-ignored): `real_research/data/widebinaries/dr4_extract_bulk/pma1/`. Full chain about
2 minutes.

## Words (frozen rule)

| statistic | word | DD(top - bottom S tercile) | both-quiet pairs vs Newton + noise |
|---|---|---|---|
| r_b (the lane's word, footing-free) | **EXCESS FOLLOWS THE MOTION CHANGE** | +0.066 +- 0.022 (+3.02 sigma) | +0.020 +- 0.014 (+1.47 sigma) |
| gamma, canonical | **EXCESS INDEPENDENT OF THE MOTION CHANGE** | -0.045 +- 0.113 (-0.40 sigma) | +0.177 +- 0.078 (+2.28 sigma) |
| gamma, alt | **MIXED** | +0.097 +- 0.115 (+0.85 sigma) | +0.126 +- 0.077 (+1.64 sigma) |

The r_b word clears its 3-sigma bar by 0.02 sigma; it is a threshold result. The gamma words disagree with it. The subsample gamma
fits have errors of 0.075 to 0.085, and the gamma fit absorbs an additive velocity into the anchored kappa (DR4NZ1 D1), so
gamma is the weaker tool for this contrast. The r_b numbers carry the lane.

## Step 1: match

Epochs: DR4 J2017.5 (data model, `.../release_2026_12_02/datamodel/gdr4_doc_index.html`); DR3 J2016.0 (Gaia DR3 documentation;
used in the record at `closure_2026_12_02/DR4MWA_milky_way_path_audit/AUDIT.md` I3). Same source_id in both extracts: 3,731,494
stars. Verified by the DR3 position propagated to J2017.5 (offset 50/90/99/99.9 percentiles 0.24 / 1.13 / 5.4 / 17 mas; 431 fail
the 50 mas test and 540 fail the 0.3 mag G test, and these are dropped). Stars whose identifier changed: 99,995 matched by
propagated position and G, unique both ways. The same query moved 30 arcsec gives 0 false matches. **Catalogue: 14,832 of 14,832
stars matched (99.22 % by identifier, the other 115 by position with changed identifiers, all within 50 mas); all 7,416 pairs
enter.**

## Step 2: detector

S = sqrt(d_mu^T C3^-1 d_mu / k), with d_mu = mu_DR4 - mu_DR3 after removing a frame term (the median per G bin x sky cell) and a
negligible perspective term. k is the empirical median scale per G x colour bin over the 3.83 million matched stars. The median of
k for the catalogue's stars is 2.3: the measured motion change is 1.5 times the DR3 stated error, or 4.7 times the DR4 stated
error. Catalogue stars are quiet: 1.2 % have S > 3, against 9.4 % in the field. Of the 7,416 pairs, 39 % are both-quiet,
170 have S_pair > 3, and the S_pair terciles are 1.094 / 1.580.

## Step 3: validation: PASS (thresholds written after the numbers, as the criteria state)

| group | n | fraction S > 3 | G-matched field | G + RUWE-matched field |
|---|---|---|---|---|
| any star in a DR4 `nss_ids` file | 5,998 | 0.488 +- 0.007 | 0.120 (+57 sigma) | 0.411 (+12 sigma) |
| DR3 non_single_star > 0 | 71,867 | 0.689 | 0.125 | 0.544 |
| NSS-off-rung components absent from the catalogue | 1,120 | 0.051 +- 0.007 | 0.114 (-9.7 sigma) | 0.041 (+1.4 sigma) |
| ... the listed star itself | 500 | 0.094 +- 0.013 | 0.124 (-2.3 sigma) | 0.071 (+1.8 sigma) |

By table, fraction S > 3: two-body orbit 0.57, masses 0.59, acceleration 0.64, multiple orbits 0.76, RVS orbits 0.66,
non-linear spectro 0.95, against resolved pair 0.36, multiplicity 0.16 and optical pair 0.11. **The NSS-off-rung control the
brief named fails.** Its listed stars passed the catalogue's quality cuts (RUWE < 1.4, median G 11.3). Their fraction S > 3 inside
the orbit tables is only 0.04 to 0.05, so their solutions sit mostly outside the detector's window. Yet DR4HC1 found that these
pairs carry a large r_b excess (+0.139). So that excess comes from companions S cannot see. (b) Field, six RUWE bins: 0.010,
0.013, 0.019, 0.068, 0.326, 0.549. Over-luminosity bins (below ridge to 0.9-1.5 mag above): 0.046, 0.079, 0.132, 0.167, 0.209,
0.226. Both rise monotonically. (c) After calibration the median S is 1.150 to 1.222 in every G, parallax and sky bin. The tail
is not flat: P(S > 3) is 0.20 at G 4-5 and 0.036 at G 20, and it rises from 0.085 to 0.142 toward small distances, so detection
reach grows for bright, near stars. T1 and the P_pair variant control this.

## Step 4: excess (measured weighted mean r_b minus Newton + noise; gamma minus Newton + noise, per footing)

| group | n | r_b measured | excess r_b | gamma canonical (excess) | gamma alt (excess) |
|---|---|---|---|---|---|
| all | 7416 | +0.0438 +- 0.0092 | +0.041 +- 0.009 (+4.4 s) | 1.1375 +- 0.044 (+0.133, +3.0 s) | 1.1525 +- 0.046 (+0.150, +3.2 s) |
| both quiet | 2897 | +0.0237 +- 0.0138 | +0.020 +- 0.014 (+1.5 s) | 1.1775 +- 0.078 (+0.177, +2.3 s) | 1.1275 +- 0.076 (+0.126, +1.6 s) |
| not both quiet | 4519 | +0.0672 +- 0.0132 | +0.064 +- 0.013 (+4.9 s) | 1.1175 (+0.110, +2.0 s) | 1.1600 (+0.154, +2.6 s) |
| S tercile 1 | 2472 | +0.0216 +- 0.0146 | +0.019 +- 0.015 (+1.3 s) | 1.1675 +- 0.084 (+0.168) | 1.0975 +- 0.083 (+0.097) |
| S tercile 2 | 2472 | +0.0356 +- 0.0149 | +0.033 +- 0.015 (+2.2 s) | 1.0875 (+0.078) | 1.1400 (+0.130) |
| S tercile 3 | 2472 | +0.0866 +- 0.0159 | +0.085 +- 0.016 (+5.3 s) | 1.1300 +- 0.075 (+0.123) | 1.2025 +- 0.079 (+0.194) |
| S_pair > 3 | 170 | +0.458 +- 0.108 | +0.456 +- 0.108 (+4.2 s) | no fit | no fit |
| S_pair <= 3 | 7246 | +0.0394 +- 0.0098 | +0.037 +- 0.010 (+3.8 s) | 1.1325 (+0.129, +2.8 s) | 1.1575 (+0.156, +3.2 s) |

DD in r_b: T3 - T1 +0.066 +- 0.022 (+3.02 s); not-quiet minus quiet +0.044 +- 0.019 (+2.29 s); S > 3 minus the rest
+0.419 +- 0.108 (+3.87 s). Variant P_pair (each star's S percentile within its own G bin): +0.075 +- 0.021 (+3.54 s). Newton +
noise is +0.002 to +0.003 in every group. Group medians: T3 is 0.35 mag fainter than T1, 13 pc farther and 0.05 Msun lighter in
total mass; its motion change is dv_max 0.068 km/s (0.14 v_circ), against 0.025 km/s (0.05 v_circ) in T1.

**Cleanest RUWE third (RUWE_max <= 1.0127, 2,468 pairs).** There is no excess here to split: all +0.009 +- 0.015, both quiet
+0.006 +- 0.021, T1 +0.016, T3 +0.011, DD -0.005 +- 0.034. gamma: all 1.0650 / 1.0750, both quiet 1.1375 +- 0.16 / 1.2225 +- 0.17.
Every word here is MIXED, because neither side clears its bar.

**Low-mass half (3,708 pairs).** All +0.073 +- 0.014. Both quiet +0.019 +- 0.019 (+1.0 s). T1 +0.024 +- 0.021, T2 +0.074,
T3 +0.118 +- 0.024. DD(T3 - T1) +0.094 +- 0.031 (+2.98 s); not-quiet minus quiet +0.079 +- 0.024 (+3.28 s). Words: r_b MIXED
(2.98 sigma, just under the bar), gamma canonical INDEPENDENT (DD -0.64 s, quiet +2.55 s), gamma alt MIXED. Quiet-pair gamma is
1.3125 +- 0.119 / 1.2825 +- 0.138.

S > 3 inside the two subsamples (25 and 92 pairs) is NOT EVALUABLE. Several bins hold one or two pairs, and their bootstrap error
is zero, so those bins dominate the weighted mean. The table rows in `pma1_results.out` show this.

## Step 5: the same pairs with DR3 motions (three lines)

1. Each pair's relative motion changed between releases by 0.041 km/s at the median (0.084 v_circ; 90th percentile 0.11 km/s).
   In calibrated units Q_pair has median 0.94, below the 1.18 of independent noise, because part of the single-star change is a
   sky-correlated term that cancels within a pair. 1.1 % of pairs are above 3. vtilde_DR3 / vtilde_DR4 is 1.02 at the median
   (5-95 %: 0.65-1.68).
2. With DR3 motions the r_b excess is +0.058 +- 0.008 against Newton + noise with DR3's stated errors (+0.020). Per bin, from
   small to large s: +0.029, +0.053, +0.139, +0.113, +0.188, +0.154, +0.220. gamma is 1.3025 / 1.3075 against 1.047, an excess of
   +0.255 / +0.260 (DR4: +0.133 / +0.150). DR3's stated errors are at least about 1.5 times too small here (k), and the mock does
   not include that, so part of the DR3 excess is noise.
3. The pairs that carry the excess are the pairs whose relative motion changed. Pairs above the Newton model's 90th vtilde
   percentile make up 15.7 % of the catalogue (Newton: 10 %), and 3.7 % of them have Q_pair > 3, against 0.64 % of the rest. By
   Q_pair tercile the DR4 r_b excess is +0.007 +- 0.016 / +0.053 / +0.080 +- 0.015 (DD +3.36 s). With DR3 motions it is +0.005 /
   +0.037 / +0.130. In gamma the order reverses: QP3 gives 0.9825 / 1.0050 and QP1 gives 1.1925 / 1.1325 (DD canonical
   -2.10 s, alt -1.28 s).

## Step 7: what the detector can and cannot see (`pma1_sensitivity.out`, computed before step 4)

The calibrated per-axis width of the motion change for the catalogue's stars is 0.030 km/s at the median (0.016-0.062), so S = 3
needs about 0.09 km/s. For a dark companion on a circular orbit around a 0.55 Msun star, with median phase and orientation, S
sees periods of about 3 to 100 yr: 0.1 Msun up to P of about 80 yr, 0.23 Msun at 130 yr, 0.5 Msun at 200 yr, and down to 0.007
to 0.03 Msun at P of 5 to 30 yr. **It is blind below about 2 yr, where the orbit averages out, and above a few centuries, where
the velocity is constant over both spans. It is also blind to luminous companions, whose photocentre barely moves.** A companion
that adds 0.14 km/s (0.1 km/s per axis, the size of DR4HC1 H8's best setting) is invisible at every period. One that adds
0.28 km/s is seen only at P of 5 to 20 yr. Stellar companions that add 0.1 to 0.3 km/s have periods of 10^3 to 10^4 yr and are
invisible. So **a null from S could not have spoken against long-period companions, and the positive result speaks only about
companions inside the 3-100 yr window.**

## Checks and twins

- K1: the registered seven r_b reproduced to 4 decimals. K2: every catalogue star found in the detector table. DR4HC1's mock
  identity and fast r_b identity hold. K5: the DR4 relative proper motion x distance reproduces the catalogue's v_perp to 1e-3 for
  every pair. PASS.
- T1 (S_pair shuffled within 0.5-mag bins of the fainter star's G, 20 seeds): 1 of 20 |pulls| > 2 (max +2.06), mean DD +0.009.
  PASS.
- T2 (0.2 km/s per axis planted on the T3 pairs of each mock): T1's shift is exactly 0 and T3's is +0.390 +- 0.003, so the planted
  DD is 17.9 data sigma. PASS.

## Reading (no theory of gravity is judged here)

In r_b, the excess sits where single stars or pairs changed their motion between DR3 and DR4. The top S tercile is about 4.5
times the bottom one, and the both-quiet pairs are within 1.5 sigma of Newton + noise. The pair-level version gives the same
pattern (+0.007 in the unchanged third, +0.080 in the changed third). Two things hold the word back from being clean. First, the
both-quiet pairs keep a positive excess of +0.020 +- 0.014 in r_b and +0.18 / +0.13 in gamma, so a residual is not excluded.
Second, the gamma fit shows no trend with S. Inside the cleanest RUWE third the excess is absent overall, which repeats DR4HC1's
RUWE finding. Unseen companions with periods of years to a century would produce this pattern, and so would any added velocity confined to pairs that change their motion over 34 to 66 months.

One alternative this lane cannot exclude is a release-specific (non-nested) part of the DR4 proper-motion error. Such an error
enters both the motion change and the DR4 velocity, so it would correlate S with vtilde the way companions do. The data allow it
in size: the measured change is 4.7 times DR4's stated error, and DR4NZ1 needed about 5 times to reproduce the excess. Under the
nested-data picture, where DR4 contains DR3's span and the change is DR3's extra noise, S and the DR4 noise are uncorrelated.
Two observations fit that picture: DR4's r_b is well below DR3's, and the DR3-motion r_b of the changed third is larger than the
DR4 one. But no joint DR3 + DR4 noise mock was built, so this stays open.

## What was not done

- No joint DR3 + DR4 noise mock (correlated releases with a release-specific error term) to bound the noise-selection
  alternative above.
- The DR3-motion Newton + noise mock uses DR3's stated errors uninflated and no parallax-motion correlations.
- Mocks are not re-selected by the catalogue cuts (as in DR4NZ1 / DR4HC1).
- S > 3 inside the two subsamples is not evaluable (single-pair bins).
- The sensitivity is for dark companions on circular orbits around the median star. Eccentric orbits, luminous companions and the
  Gaia scan pattern near P = 1 yr were not modelled.
- Nothing was pushed.
