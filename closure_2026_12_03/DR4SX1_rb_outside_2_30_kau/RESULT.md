# DR4SX1 result: the DR4 excess r_b outside the registered 2-30 kAU window

**POST HOC. Information only. No weight for any registered label in either direction** (the registered DR4 wide-binary
labels stay UNDECIDED on both footings). Statistical errors only. kappa = 1/2 FITTED. Canonical and alt footings never
pooled. Nothing is adopted. Nothing here says the data confirm, support or rule out a theory: the numbers are
measurements and distances from templates.

Owner's question (2026-12-03 about 02:05 UTC): "anything we can work with the data we have already fetched?"
Criteria: `FROZEN_CRITERIA.md`, committed alone first (62eb8cddd6), before any velocity outside 2-30 kAU was formed.
No network was used. Only pairs with d < 250 pc were passed on (asserted in code before any velocity was formed); the
250-286 pc candidates of the extract were never given a velocity, proper-motion difference, vtilde, r_b or gamma.

## The two words

- **Below 2 kAU: EXCESS ALREADY PRESENT BELOW 2 kAU, AT THE 2-30 kAU LEVEL.** Pooled 0.3-2 kAU excess over Newton + noise
  + perspective: **+0.0377 +- 0.0063 (6.0 sigma)**. The 2-30 kAU pool of the same sample: +0.0545 +- 0.0090. Their
  difference, +0.017 +- 0.011 (1.5 sigma), is below the 2-sigma line, so the qualifier is "at the 2-30 kAU level". All three
  close-word twins passed.
- **30-100 kAU: NO WORD (twin TW2 failed); the frozen rule alone gives UNDECIDED on both footings.** The far pool is
  -0.018 +- 0.058 (216 pairs): no excess over Newton + noise + perspective there.

In plain words: in this statistic the excess does not switch on with separation. It is already there in close pairs
(300-2,000 AU, internal accelerations about 20-1,000 a0, where the acceleration templates put only +0.004 to +0.006),
at about the size it has at 2-30 kAU. Beyond 30 kAU the few pairs left show no excess at all, but the test there has no
power to tell the templates apart.

## Per-bin table (sample U; all numbers are r_b, DP8's statistic against DP8's model population extended to 0.3-100 kAU)

"Newton" = Newton + Gaia noise + perspective, conditioned mock skies (mean of 64). Delta = measured - Newton. T = the
pipeline's declared shape at T_f (1.1375 canonical, 1.1575 alt). Bare = the bare law (Arm A, ARA5's B_M1). COMP = a fixed
added velocity (DR4HC1's best setting: 0.10 km/s per axis on a random half). Flat-e = Newton if eccentricities were flat.

| bin kAU | n | r_b measured | Newton | Delta (sigma) | T can | T alt | bare can | bare alt | COMP | Newton flat-e |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.3-0.5 | 3221 | +0.027 +- 0.014 | -0.003 | +0.030 (+2.2) | -0.002 | -0.002 | -0.003 | -0.003 | +0.002 | +0.120 |
| 0.5-0.75 | 3509 | +0.052 +- 0.013 | +0.001 | +0.052 (+3.9) | +0.003 | +0.003 | +0.001 | +0.002 | +0.008 | +0.119 |
| 0.75-1 | 2628 | +0.029 +- 0.014 | -0.000 | +0.030 (+2.1) | +0.004 | +0.004 | +0.002 | +0.002 | +0.010 | +0.123 |
| 1-1.5 | 3465 | +0.033 +- 0.014 | -0.000 | +0.034 (+2.4) | +0.007 | +0.008 | +0.006 | +0.008 | +0.012 | +0.118 |
| 1.5-2 | 2076 | +0.048 +- 0.015 | +0.005 | +0.043 (+2.9) | +0.018 | +0.019 | +0.020 | +0.026 | +0.022 | +0.123 |
| 2-3 | 2440 | +0.039 +- 0.015 | -0.001 | +0.041 (+2.7) | +0.022 | +0.024 | +0.035 | +0.045 | +0.025 | +0.116 |
| 3-5 | 2377 | +0.033 +- 0.018 | +0.002 | +0.031 (+1.7) | +0.044 | +0.049 | +0.082 | +0.101 | +0.039 | +0.122 |
| 5-7 | 1156 | +0.092 +- 0.021 | +0.000 | +0.092 (+4.4) | +0.068 | +0.076 | +0.130 | +0.159 | +0.055 | +0.121 |
| 7-10 | 938 | +0.065 +- 0.029 | +0.005 | +0.060 (+2.1) | +0.093 | +0.104 | +0.156 | +0.190 | +0.074 | +0.124 |
| 10-15 | 775 | +0.109 +- 0.035 | +0.018 | +0.091 (+2.6) | +0.124 | +0.138 | +0.172 | +0.209 | +0.119 | +0.132 |
| 15-20 | 399 | +0.052 +- 0.046 | +0.020 | +0.032 (+0.7) | +0.140 | +0.155 | +0.175 | +0.213 | +0.155 | +0.144 |
| 20-30 | 324 | +0.171 +- 0.056 | +0.057 | +0.114 (+2.0) | +0.181 | +0.201 | +0.212 | +0.249 | +0.217 | +0.157 |
| 30-40 | 114 | +0.093 +- 0.064 | +0.109 | -0.016 (-0.2) | +0.236 | +0.255 | +0.261 | +0.300 | +0.308 | +0.195 |
| 40-50 | 49 | +0.398 +- 0.200 | +0.210 | +0.188 (+0.9) | +0.327 | +0.343 | +0.350 | +0.390 | +0.436 | +0.302 |
| 50-100 | 53 | +0.105 +- 0.162 | +0.272 | -0.167 (-1.0) | +0.388 | +0.408 | +0.408 | +0.441 | +0.532 | +0.354 |
| (info) 50-70 | 40 | +0.045 +- 0.189 | +0.226 | -0.182 | +0.338 | | +0.359 | | +0.505 | |
| (info) 70-100 | 13 | +0.176 +- 0.247 | +0.457 | -0.281 | +0.561 | | +0.573 | | +0.657 | |

Registered reference (DP8, 12-02, the 7,416-pair catalogue, 2-3 ... 20-30 kAU): +0.031 +0.029 +0.081 +0.063 +0.073 +0.049
+0.104. U's 2-30 kAU part holds all 7,416 registered pairs plus 993 more (no cut 12, no vtilde-error cut).

Pools with the data's weights (`sx1_pools.out`), excess over Newton:

| pool | measured | T can / alt | bare can / alt | COMP | flat-e Newton |
|---|---|---|---|---|---|
| close 0.3-2 kAU | **+0.0377 +- 0.0063** | +0.005 / +0.006 | +0.004 / +0.006 | +0.010 | +0.120 |
| mid 2-30 kAU (U) | **+0.0545 +- 0.0090** | +0.054 / +0.061 | +0.091 / +0.112 | +0.051 | +0.118 |
| far 30-100 kAU | **-0.018 +- 0.058** | +0.125 / +0.143 | +0.149 / +0.188 | +0.209 | +0.086 |

The close pool sits 5.1 / 5.1 sigma above the declared shape's close prediction (canonical / alt), 5.3 / 5.0 sigma above
the bare law's and 4.4 sigma above COMP's. Between the close and mid pools the templates put a switch-on of +0.041 (COMP),
+0.049 / +0.055 (declared shape) and +0.087 / +0.106 (bare law); the data show +0.017 +- 0.011.

## Pooled 0.3-2 kAU against Newton and against RPC1

- Measured pooled close r_b (thermal-eccentricity model, as DP8): **+0.0380 +- 0.0062**; Newton + noise + perspective there
  is +0.000 (pooled), so the excess is +0.038 +- 0.006.
- RPC1 (3,327 DR4 `nss_resolved_pair` joint solutions, 50-400 AU, 25-100 pc): velocity scale 1.070 +- 0.013 against the same
  thermal model, i.e. +0.070. The close pool here is 2.2 sigma below it; against RPC1's fitted-share 1.058 +- 0.019 it is
  1.0 sigma below. Both sit above Newton-thermal at accelerations where no template predicts an excess.
- Overlap: at most 111 of the 14,899 close pairs here (0.7 %) appear among RPC1's archive rows (an upper bound on the
  overlap with its 3,327; the two use different astrometry: two gaia_source solutions here, one joint solution there).

## Twins (one mock sky each, seeds outside the 64)

| twin | what was planted | close pool | mid pool | far pool | close word | far words can / alt | pass |
|---|---|---|---|---|---|---|---|
| TW1 | declared shape at 1.137, canonical a0 | -0.003 +- 0.005 | +0.064 +- 0.009 (predicted +0.061) | +0.063 +- 0.045 | NO EXCESS BELOW 2 kAU | UNDECIDED / UNDECIDED | yes (all three conditions) |
| TW2 | 0.30 km/s per axis on every pair | +0.157 +- 0.007 | +0.681 +- 0.013 | +1.280 +- 0.082 | EXCESS ALREADY PRESENT (below the 2-30 kAU level) | ACCELERATION LAW / ACCELERATION LAW | close yes; **far NO** |
| TW3 | Newton, orbit draws shuffled within bins | -0.001 +- 0.006 | +0.011 +- 0.007 | -0.003 +- 0.043 | UNDECIDED | UNDECIDED / UNDECIDED | yes |
| TW2b (info) | COMP itself | +0.022 +- 0.006 | +0.049 +- 0.008 | +0.214 +- 0.082 | EXCESS ALREADY PRESENT | UNDECIDED / UNDECIDED | (information) |

So the close-pair estimator responds as it should: a planted law is absent below 2 kAU and recovered at 2-30 kAU; a
planted added velocity shows up below 2 kAU; a null reads zero. The far rule failed TW2: a large added velocity reads as
"GROWTH FOLLOWS THE ACCELERATION LAW". The reason is visible in the twin: once the added velocity dominates, the builder's
own 5 Msun bound in the pair search (stage C, which the mocks condition on) and the VTCAP cap stop the growth, so its far
bins come out flat (+1.26, +1.36, +1.23), like a saturated law; the linearly scaled COMP shape cannot follow that. TW2b
(COMP planted) and TW1 (law planted) both read UNDECIDED in the far bins: with about 216 pairs the far test cannot tell the
two growths apart in either direction.

Far chi2 on the data (3 dof, amplitude fitted on the seven 2-30 kAU bins; information since the word is NO WORD):
declared shape 6.5 (p 0.089) canonical / 6.7 (p 0.082) alt; COMP 13.1 (p 0.004); bare law 4.8 (p 0.19) / 4.9 (p 0.18);
zero excess 2.0 (p 0.57); flat at the mid level 3.4 (p 0.33). Unscaled (as frozen): declared shape 8.0 / 9.7, COMP 18.0,
bare law 10.2 / 14.5.

## Information rows (no words)

| sub-sample | close pool | mid pool | far pool |
|---|---|---|---|
| RUWE cleanest third (RUWE_max <= 1.0127, DR4BT1's edge) | +0.016 +- 0.013 | +0.020 +- 0.014 | -0.08 +- 0.08 |
| RUWE top third (> 1.0386) | **+0.063 +- 0.008** | **+0.116 +- 0.016** | -0.11 +- 0.08 |
| angular separation >= 4 arcsec only | +0.035 +- 0.008 | +0.055 +- 0.009 | -0.015 +- 0.057 |
| G5-covered pairs, cut 12 not applied (1.5-40 kAU) | +0.043 +- 0.017 (1.5-2 kAU only) | +0.054 +- 0.009 | -0.02 +- 0.08 |
| the same pairs with cut 12 applied (A17 reading) | +0.038 +- 0.015 (1.5-2 kAU only) | +0.045 +- 0.009 | -0.01 +- 0.07 |
| against Newton with flat eccentricities | -0.082 +- 0.006 | -0.064 +- 0.009 | -0.10 +- 0.06 |

- RUWE: the excess sits mostly in the high-RUWE pairs at every separation below 30 kAU, as DR4BT1 found at 2-30 kAU. In
  the cleanest third it is +0.016 +- 0.013 (close) and +0.020 +- 0.014 (mid), neither 2 sigma. Note that close pairs carry
  higher RUWE through blending: 2,382 of the 3,221 pairs at 0.3-0.5 kAU are in the "top third" by DR4BT1's edges, and only
  327 in the cleanest.
- Blending: keeping only pairs wider than 4 arcsec (770 of 3,221 at 0.3-0.5 kAU, 1,619 of 3,509 at 0.5-0.75, all beyond
  1 kAU) leaves the close excess at +0.035 +- 0.008 (4.6 sigma).
- Cut 12 lowers the 2-30 kAU excess of the covered pairs by about 0.009 and the 1.5-2 kAU bin by about 0.005 (the same pairs
  with and without it; not independent).
- Eccentricity: the measured close and mid levels both sit between the thermal and the flat Newtonian expectations (+0.000
  and +0.120 close), as RPC1's did at 50-400 AU. The close pairs' vtilde shape ratio q75/q25 is 2.214 +- 0.021, against
  2.113 for the thermal model and 1.914 for the flat one (every close bin the same way, 2.17-2.25). A flatter eccentricity
  law makes the distribution narrower, not broader, so a thermal-flat mixture cannot produce both the measured median and the
  measured width; a broadened upper part of the distribution (added velocities, or a different eccentricity law plus a
  scale offset) can. Information only.
- Noise: proper-motion errors x 1.3 move the Newton prediction by +0.0005 (close), +0.002 (mid), +0.010 (far). Perspective
  matters only beyond 20 kAU: without it Newton is +0.017 / +0.028 / +0.026 in the three far bins instead of +0.109 / +0.210
  / +0.272.
- Expected chance pairs among U's pairs (sum of R): under 0.1 per close bin; 0.19-1.0 per 2-30 kAU bin; 0.48 / 0.21 / 0.16 /
  0.09 at 30-40 / 40-50 / 50-70 / 70-100 kAU. The R < 0.01 cut removed 50-62 % of the remaining candidates at 30-50 kAU and
  76-90 % at 50-100 kAU (`sx1_build.out`).

## Checks

- K0 (before freezing): DP8's population extended through its own smin/smax arguments moves DP8's seven registered r_b by
  at most 0.0083 (0.26 sigma_b; the populations' own median noise). PASS.
- K1: this lane's mock function equals DR4NZ1's `mock_observables` bit for bit (f1.0 and PERSP). PASS.
- K2: the extended orbit sampler at [1, 60] kAU equals DR4NZ1's `draw_orbits`. PASS. K3: the pool function (thermal) equals
  DR4NZ1's `orbit_pool`. PASS.
- K4: the wrapped `frozen_cuts` with the 2-30 kAU line and the registered A17 cut-12 patch reproduces G8's cut flow from
  "d<250" through "NSS screen" exactly (104,007 ... 8,951). PASS. K4b: the replica used for the per-bin flow equals
  `frozen_cuts`' own flow and keep mask. PASS.
- K5: the fast mock r_b equals `sepbins_data`'s ratio exactly. PASS. K6: the registered pairs inside U reproduce K0's
  extended-population r_b exactly. PASS.
- Conditioning: 149-179 of 23,524 pairs redrawn per sky on average, none left unresolved.

## Cuts not applied, and every caveat

- **Cut 12 (NSS screen) NOT APPLIED** in sample U at any separation: the multiple-star tables were fetched only for the G5
  superset, which covers 1.5-30 kAU (and 58 % of 30-40 kAU). Where covered it is shown above as information.
- **Cut 15 (vtilde-error cut) NOT APPLIED**: the parallax-pm correlations exist only for the 2-30 kAU components. The mocks
  set those correlations to 0 for the 15,115 pairs outside 2-30 kAU.
- **Cut 13** used the builder's extract fallback (`third_star_flags`) for every pair, not the registered archive cones; it
  flagged 2 pairs. Stage D already removes any star in two candidate pairs, so the extract fallback adds little; the cone
  form found 19 of 8,951 in the registered chain. One strictness addition (shell rule): 877 neighbours whose mean distance
  with the primary is >= 250 pc were dropped before any proper-motion difference was formed.
- The model is thermal Newton. Flat vs thermal moves every bin by about 0.12. The real eccentricity law of wide binaries
  is not known to this precision and may change with separation; the close-pair excess against thermal Newton can come from
  the eccentricity law (with a scale offset), unresolved inner companions, blending at 1-4 arcsec, or a velocity- or
  mass-scale error. RPC1 shows a similar offset at 50-400 AU.
- Close pairs: median angular separation 2.8 arcsec at 0.3-0.5 kAU (5th percentile 1.7 arcsec); RUWE >= 1.4 removed 44 %
  there and ipd_frac_multi_peak > 2 removed 26 % before the other cuts; the survivors are a selected, nearer subset.
- Far bins: 216 pairs; the Newton prediction there is dominated by the perspective terms (+0.1 to +0.27), computed from
  each pair's measured systemic proper motion and RV (an RV for 21,995 of 23,524 pairs; the rest drawn from DR4CS1's velocity
  model). The mocks do not model R_chance's relative-motion feature or the RV screen; both act only near the 5 Msun bound
  (stage C, which is modelled).
- Statistical errors only. The bins share no pairs, but the pools use the data's bootstrap errors plus the mock mean's error.
- This lane's sample U is not the registered sample; its 2-30 kAU excess (+0.0545 over conditioned Newton) is higher than the
  registered catalogue's (weighted r_b +0.0438, excess +0.041 over DR4BT1's Newton + noise) mainly because cuts 12 and 15 are off.

## Notes on implementation (not departures from the criteria's rules)

- TW1's "T(1.137) prediction" is the 64-sky T_canonical shape (T = 1.1375) scaled by 0.137/0.1375.
- TW3's within-bin permutation used its own seed (20261205930).
- `sx1_pools.py` (pooled template predictions with the data's weights) was written after the result; it reads only
  `sx1_results.json`.
- Run time: build 7 s, measurement and 64 skies 41 s, one process, nice 15, peak memory footprint about 1.3 GB.

## Small fetches that would close the missing cuts (listed, not run)

| cut | what | size |
|---|---|---|
| 12 | the registered in-list NSS query (16 counted tables + all_source_flags) for the components outside the G5 superset: about 26,500 ids (0.3-1.5 kAU and 30-100 kAU pairs of U) | a few MB (member rows only) |
| 15 | parallax_pmra_corr, parallax_pmdec_corr from gaia_source for the same stars | under 1 MB (the 2-30 kAU cache of 26,262 stars is 631 KB) |
| 13 (cone form) | all-source neighbour cones (30 kAU at each pair's distance) for the about 15,100 pairs of U outside 2-30 kAU | about 1-2 GB by the bulk route (the registered 8,769 pairs took 1.1 GB) |

## Files

- `FROZEN_CRITERIA.md` (62eb8cddd6, committed alone first).
- `sx1_precount.py/.out/.json` (counts before freezing, no velocity), `sx1_model.py/.out/.json` (extended model, K0, before
  freezing), `sx1_build.py/.out/.json` (sample U, K4, per-bin cut flow, overlaps), `sx1_run.py`, `sx1_results.out/.json`
  (measurement, mocks, checks, twins, words, information), `sx1_pools.py/.out/.json`.
- Scratch, git-ignored (`real_research/data/widebinaries/dr4_extract_bulk/sx1/`): sample U, 23,524 pairs, sha256
  d33195d271bf28f6f961354b84cd1ad9417072f034d06aba1b6818313d07a199; the extended model populations (thermal, flat).

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. No registered label changes.
