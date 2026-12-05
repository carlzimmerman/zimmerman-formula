# DR4TS1 result: companion fingerprints inside the DR4 wide-binary pipeline (eight split tests)

**POST HOC, INFORMATION ONLY. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.** Earlier lanes saw
these velocities. kappa = 1/2 and 5.41 FITTED. Footings never pooled (a footing enters only through a planted template). Rule 6
and P9 stay ADOPTED. Adopts nothing. Nothing here says the data confirm, support, rule out, prove, favour or close anything.

Commits: inventory 1d6fddbaf8; criteria alone 2fed88a0a8; mock-side code 577a1dfbf1; forecasts c3a1f1dc95 (before any data
number); data-side code ad96271898; one data run 3d83870a4e. No departures. No network. Owner's priority:
`closure_2026_12_05/OWNER_DECISION_2026-12-05_PRIORITISE_GAMMA.md`.

## Read this first: what these tests can and cannot tell

Every statistic here is a **difference**: excess in one group of pairs minus excess in another (T1, T2, T5, T7, T8), or tail
excess minus core excess (T4). A boost of gravity acts on all pairs alike at a given acceleration, so it nearly cancels in these
differences. The forecasts show it: on every split the planted boost (all four templates) reads within about 0.01-0.06 of plain
Newton. So:

- **SPLIT AS COMPANIONS PREDICT** means the data carry a companion-like fingerprint of about the size the forward model's
  companion population predicts. **It does not say that no boost lies underneath**: a boost plus companions would read the same.
- **SPLIT AS A BOOST PREDICTS** means the split shows no difference. Plain Newton with no companions in the flagged stars reads
  the same.

## Table (sample U, d < 250 pc, 23,308 pairs at 0.3-30 kAU; headline statistics)

Values are the record's r_b excess over the 64 Newton + noise + perspective reference skies, pooled with fixed velocity-free
weights. sigma = bootstrap over pairs (B = 200) plus reference Monte Carlo. "sep" = forecast separation, boost against companions,
in sigma (Tc1 / Ta1 / Tc2 / Ta2 = declared shape at 1.0725 canonical / 1.0900 alt / 1.1375 canonical / 1.1575 alt).

| test | on disk? | sep (Tc1 / Ta1 / Tc2 / Ta2) | word (all four templates) | group A | group B | data statistic | forecast: companions C (HI, LO) / boost |
|---|---|---|---|---|---|---|---|
| T1 ridge vs photometric excess, 2-30 kAU | yes | 2.91 / 2.79 / 3.01 / 2.84 | **SPLIT AS COMPANIONS PREDICT** (z vs companions +0.28; vs boost +2.29 to +2.68) | >= 0.35 mag above ridge: +0.0959 (n 2,321) | both on the ridge: +0.0412 (n 2,703) | DD +0.0547 +- 0.0243 | +0.048 (+0.053, +0.027) / -0.012 to -0.002 |
| T2 strict multiplicity veto, 0.3-2 kAU | yes | 3.89 / 4.40 / 3.93 / 3.31 | **SPLIT AS A BOOST PREDICTS** (vs companions -2.60; vs boost +0.74 to +1.26) | flagged: +0.0510 (n 2,586) | clean: +0.0337 (n 12,313) | DD +0.0173 +- 0.0174 | +0.063 (+0.103, +0.047) / -0.005 to +0.004 |
| T2 strict multiplicity veto, 5-30 kAU | yes | 1.28 / 0.86 / 0.87 / 1.03 | **NO POWER** | flagged: +0.1986 (n 504) | clean: +0.0641 (n 3,088) | DD +0.1346 +- 0.0436 | +0.047 (+0.043, +0.032) / -0.006 to +0.016 |
| T3 RV stability | **no** (needs the owner's GO) | - | **NOT RUN** | - | - | - | - |
| T4 core vs tail, 2-30 kAU | yes | 10.86 / 9.84 / 10.19 / 9.93 | **SPLIT AS COMPANIONS PREDICT** (vs companions +0.30; vs boost +8.32 to +8.84) | tail excess +0.1386 | core excess +0.0487 | S4 +0.0870 +- 0.0101 | +0.084 (+0.195, +0.040) / -0.004 to +0.002 |
| T5 DR3-DR4 motion-change veto, 2-30 kAU | yes | 9.92 / 7.75 / 8.65 / 6.92 | **SPLIT AS COMPANIONS PREDICT** (vs companions +0.40; vs boost +4.97 to +5.33) | S_max > 3: +0.4729 (n 240) | S_max <= 3: +0.0421 (n 8,169) | DD +0.4308 +- 0.0855 | +0.396 (+0.421, +0.324) / -0.033 to +0.002 |
| T6 variability-induced movers | tables on disk, 0 pairs | - | **NO POWER** (by count) | - | - | - | - |
| T7 identical twins, 2-30 kAU | yes | 1.15 / 1.29 / 1.79 / 1.39 | **NO POWER** | colour twins, abs dG >= 0.25: +0.1014 (n 103) | abs dG < 0.10: -0.1066 (n 265) | DD +0.2080 +- 0.0997 | +0.091 (+0.145, +0.054) / -0.064 to -0.020 |
| T8 latitude, matched d and s, 2-30 kAU | yes | 0.71 / 0.26 / 0.55 / 0.49 | **NO WORD** (twin TW-S failed, +2.21 sigma); also NO POWER | abs b < 20 deg: -0.0050 (n 762) | abs b >= 40 deg: +0.0616 (n 762) | DD -0.0665 +- 0.0370 | -0.007 / +0.004 to +0.018; LEAK -0.006 |
| T8b the same on V (250-500 pc) | yes | 0.72 / 0.12 / 0.27 / 0.28 | **NO POWER** | +0.0674 (n 1,907) | +0.1052 (n 1,907) | DD -0.0378 +- 0.0296 | -0.004 / -0.008 to +0.013; LEAK -0.008 |

Checks: K1 (the 64 reference skies equal DR4PZ1's stored skies) 64/64 on U and V; K2 (this lane's sky function equals
`td1_lib.sky_cx` bit for bit) 4/4 on U and V; K3 (the data's r_b of all U pairs equals DR4SX1's) exact. Known answers: KA1
(Newton skies with no companions read no difference) PASS on every statistic (largest 2.0 SEM); KA2 (the planted companion
population recovered by T1, T2 and T4, in the forecast direction) PASS (+6.5 to +49 SEM); TW-4 PASS. Twins (label shuffled): PASS
on every split except T8 on U (+2.21 sigma at seed 11; 1 of 20 shuffles beyond 2 sigma).

## Which tests had power, and what they read

Four tests had power at the frozen 2-sigma line: T1, T2 below 2 kAU, T4 and T5. T4 and T5 had the most (7 to 11 sigma between the
two readings).

- **T1 (ridge).** Pairs with a star at least 0.35 mag above the main-sequence ridge carry +0.055 +- 0.024 more excess than pairs with
  both stars on the ridge, the size the companion model predicts (+0.048) and 2.3 to 2.7 sigma above a boost alone. This matches
  DR4HC1 H1 (+0.054 +- 0.022 on the registered catalogue).
- **T2 below 2 kAU (strict veto).** The flagged close pairs carry only +0.017 +- 0.017 more than the clean ones; the companion model
  predicted +0.063 (2.6 sigma away). Word: SPLIT AS A BOOST PREDICTS, which here means no difference (see the box above).
- **T4 (core vs tail).** The excess is tail-heavy: +0.139 in the 85th to 95th percentiles against +0.049 at the median, S4 +0.087 +-
  0.010, where the companion model predicts +0.084 and a boost alone -0.004 to +0.002 (8.3 to 8.8 sigma from the boost alone).
- **T5 (motion change).** The 240 wide pairs in which a star's proper motion changed significantly between DR3 and DR4 carry an
  excess of +0.47; the other 8,169 carry +0.042. The difference, +0.431 +- 0.086, is the size the companion model predicts (+0.396).
  This extends DR4PMA1 (top vs bottom S tercile, +3.02 sigma, on the registered catalogue) to the veto form.

**In plain words.** In the three statistics with the most power (T1, T4, T5) the data show the fingerprint ordinary hidden
companions leave in this pipeline, at about the size the record's companion population predicts. In the fourth (the strict veto
below 2 kAU) they do not.

## What cuts against each reading

**Against a boost alone (no companions):** T1, T4 and T5 each sit more than 2 sigma from it (2.3 to 8.8 sigma). The excess
concentrates in over-luminous pairs, in pairs whose motion changed between releases, and in the tail of the velocity
distribution. A boost alone puts none of that there.

**Against the companion reading as modelled:**
1. T2 below 2 kAU: the flagged close pairs carry too little (2.6 sigma below the model). The data flag there is mostly
   ipd_frac_multi_peak >= 1 (2,355 of 2,586 close flagged pairs). At separations of a few arcsec the pair's own partner can trigger
   it, and the forward model does not model that flag. The table-only sub-flag (the 19 NSS tables) gives DD +0.086 on 172 close
   pairs (information, no error computed).
2. Counts: the companion skies hold about 615 wide pairs with S_max > 3; the data hold 240; noise alone gives about 180. The
   model's population of companions with periods of 3-100 years is too rich, or the data's cuts remove more of them, by a factor of
   about 7 in the excess count. In the close pool the model also predicts a much larger motion-change split (+0.36) than the data
   show (+0.116 +- 0.032).
3. Close-pool ridge split (information): +0.136 +- 0.018, 5.3 sigma ABOVE the companion model's +0.039. BP and RP photometry of
   pairs a few arcsec apart is blended, which can move stars off the ridge without any companion. The wide-pool word does not have
   this problem to the same degree.
4. A tail-heavy excess (T4) is what any added velocity with heavy tails gives: companions, but also error tails heavier than the
   stated errors, chance-aligned pairs, or a wrong eccentricity distribution. T4 does not tell these apart.
5. Levels (information, no errors computed, not frozen): the data's pooled core excess on the wide pool (+0.049) sits at the
   boost-alone core (Tc2 +0.050) and below the companions-alone core (+0.072). The clean groups' levels (T1 ridge +0.041, T5 quiet
   +0.042, T2 clean 5-30 kAU +0.064) sit where both readings put them (companions alone +0.05 to +0.06, boost alone +0.03 to +0.10).
   So the levels do not separate the readings.

**Mixture.** These statistics cannot exclude a boost under a companion population. The splits say the companion fingerprint is
present at about the modelled size. How much of the overall level is left for anything else is the question of the per-pair
companion model (DR4PG2 / DR4PG3) and the model fit (DR4FM1). It is not answered here.

## Tests without power, and T8

- T2 at 5-30 kAU: NO POWER (sep 0.9-1.3). The flagged wide pairs carry +0.135 +- 0.044 more excess, 3.1 sigma from zero and 2.0
  sigma above the companion model's +0.047 (information).
- T7 (twins): NO POWER (103 lifted vs 265 matched twins at 2-30 kAU). The lifted twins carry +0.208 +- 0.100 more (information).
- T8 latitude: NO POWER in the forecast (neither reading, nor the extinction-leak model LEAK, predicts a latitude difference
  above 0.02). On U the twin failed, so the frozen word is NO WORD. The data read DD -0.067 +- 0.037: high-latitude pairs carry
  more excess, not the dusty ones (seeds 7-16: -0.021 to -0.115). On V (more dust) -0.038 +- 0.030. A_G terciles: -0.006 (U) and
  +0.009 (V). Nothing here shows the excess growing with extinction. The modelled leak itself is too small to see (LEAK -0.006 /
  -0.008).
- T6: no U pair is in either VIM table on disk.

## Multiple comparisons

Eight tests named, all reported. T3 not run; T6 no power by count. Of the six evaluated on r_b, four had power. That gives 16
headline comparisons per reading (4 tests x 4 templates; the templates within a test are almost fully correlated, so about 4
independent comparisons). Readings more than 2 sigma away:
- from the companion reading: 4 comparisons (1 test: T2 below 2 kAU, -2.6 sigma)
- from the boost-alone reading: 12 comparisons (3 tests: T1 2.3-2.7, T5 5.0-5.3, T4 8.3-8.8 sigma)

At 4.55 % per comparison, chance gives about 0.2 per reading over 4 independent tests. Nominal significances are as listed. No
correction is applied to the words.

## Needs the owner's GO (nothing fetched)

1. **T3:** the RV variability columns (rv_chisq_pvalue, rv_renormalised_gof, rv_amplitude_robust, rv_nb_transits) for the U and V
   component stars. Only radial_velocity and its error are on disk.
2. T6 (optional): a wider VIM look-up. The tables on disk hold no U star.
3. T2 (optional): DR4 `all_source_flags` non_single_star, named in the 12-02 G5 GO and not found on disk.

## Not done

- The forward model has no colour term, no ipd flag for surviving stars, and no VIM term. Companion skies keep the real stars'
  photometry plus the model's lift, so real companions' lift is counted with the model's.
- No error is computed for the clean-group levels or the sub-flags (information only).
- Nothing was pushed.

## Compute

Inventory about 1 min. Skies: U 240 (76 s wall after the checks, 114 s CPU), V 152 (72 s wall, 102 s CPU), on 2 processes.
Forecast analysis 169 s; data run 30 s (plus a 33 s code test on a Newton mock sky). Work files 367 MB in `work/` (git-ignored).
Peak resident memory under 0.8 GB per process.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
