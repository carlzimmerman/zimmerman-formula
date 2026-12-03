# DR5F1 result: what can Gaia DR5 do for the rise test in clean pairs?

**A power forecast from mock skies.** It reads no new data and changes no registered word or registration. The DR5
pre-registration (DOI 10.5281/zenodo.24764094) is untouched and its rows stand. kappa = 1/2 and 5.41 FITTED. Footings never
pooled. Rule 6 stays ADOPTED. Nothing is adopted. Nothing here says data confirm, support, rule out or close anything.
Criteria `FROZEN_CRITERIA.md` (7824e80964, committed alone first). Code and outputs b6d97dd0a0. Departures D-F1-01, D-F1-02.

**Headline. By the frozen rule, DR5 cannot decide a slight boost on either footing.** The best design detects a true slight
boost (TP6) under companions in at most 22 / 31 of 100 skies (canonical / alt) at DR4's between-sample scatter (tau 0.018).
The DR5 errors themselves change almost nothing. A companion screen is what helps, and only through the contamination ladder.
Even with a 95 % screen and no scatter, the ladder reaches 58 / 64 of 100, not 80.

## Gate and twins

- **Gate PASS, three ways.** (1) DR4CP1's own saved skies through `cp1_run` give 18 / 2 / 54. (2) This lane's regenerated
  DR4 e = 0 skies equal DR4CP1's saved arrays bit for bit, for every cell, the clean set and all pairs, twins and main.
  (3) Scenario (a) through this lane's engine gives 18 / 2 / 54.
- **Twin Z PASS** (zero boost = companions alone) for all four statistics at (a) and at e = 0.80.
- **Twin P (perfect screen): PASS for S2, S3 and S3b. FAIL for the ladder S1** (D-F1-01). Its detection rates match
  (58 vs 58 canonical, 54 vs 54 alt). Its mean R0 is destroyed by runaway fits: once every companion is gone, the cells no
  longer spread in contamination and the slope is not identified (DR4CP1's D-CP1-01). With a perfect screen the ladder's false
  alarm rises to 8-9 of 100. S1 rows at e >= 0.95 carry this caveat.

## Forecast tables (detections out of 100 mock skies)

Columns: "det can / alt" = TP6 boost (1.0725 / 1.0900) plus DR4CP1's companions; FA = companions alone; FAx = stress
companions (0.200 km/s per axis); sigma = median error of the statistic. DR5 = central errors (parallax x 0.72, proper motion
x 0.38) and growth (U x 1.05, V x 1.20).

**tau = 0 (no between-sample scatter)**

| scenario | ladder R0 (S1) det can / alt, FA, FAx, sigma | all-pairs rise (S2) | clean set > 4" (S3) | clean set > 2" (S3b) |
|---|---|---|---|---|
| (a) DR4 as it is | **18 / 20**, 2, 0, 0.020 | 74 / 89, 0, **79**, 0.0079 | 1 / 4, 0, 0, 0.032 | 3 / 4, 0, 0, 0.028 |
| (b) DR5 errors, same cuts | 17 / 22, 2, 0, 0.019 | 76 / 93, 0, **82**, 0.0078 | 4 / 8, 0, 0, 0.030 | 4 / 7, 0, 0, 0.027 |
| (b) weak errors (x 0.80 / 0.50) | 18 / 24, 3, 0 | 80 / 95, 0, 79 | 4 / 8 | 5 / 6 |
| (b) growth none / high | 16 / 21 ; 19 / 23 | 73 / 90 ; 81 / 94 | 3 / 6 ; 4 / 8 | 4 / 5 ; 4 / 7 |
| (c) DR5 + screen 50 % | 29 / 34, 0, 1, 0.016 | 24 / 55, 0, 2 | 3 / 5 | 3 / 4 |
| (c) DR5 + screen 80 % | 46 / 52, 3, 0, 0.013 | 8 / 28, 0, 0 | 3 / 4 | 5 / 6 |
| (c) DR5 + screen 95 % | **58 / 64**, 2, 2, 0.010 | 12 / 30, 0, 0 | 3 / 3 | 3 / 4 |
| (c) 95 %, high growth | 61 / 66, 1, 2 | 15 / 34 | 3 / 3 | 3 / 5 |
| twin P: perfect screen | 58 / 54, **8**, 9 | 13 / 35 | 3 / 3 | 2 / 4 |

**(d) with between-sample scatter: ladder S1 and all-pairs S2, det can / alt (FA)**

| scenario | S1 tau 0.009 | S1 tau 0.018 | S2 tau 0.009 | S2 tau 0.018 (FAx) |
|---|---|---|---|---|
| (a) DR4 | 11 / 15 (0) | 6 / 7 (0) | 43 / 66 (0) | 15 / 25 (0; FAx 39) |
| (b) DR5, no screen | 10 / 18 (2) | 4 / 7 (0) | 48 / 61 (0) | 16 / 29 (0; FAx 35) |
| (c) screen 50 % | 23 / 32 (1) | 11 / 15 (0) | 14 / 29 | 5 / 8 |
| (c) screen 80 % | 31 / 43 (2) | 18 / 24 (0) | 6 / 16 | 4 / 6 |
| (c) screen 95 % | **50 / 56 (1)** | **22 / 31 (1)** | 10 / 15 | 5 / 9 |

The clean-set statistics (S3, S3b) detect in 0-8 of 100 in every scenario, with sigma 0.027-0.035 against a TP6-size rise of
0.026-0.037.

## Best design (frozen rule: highest detection with FA <= 5 of 100)

| tau | canonical | alt |
|---|---|---|
| 0 | all-pairs rise, no screen: 76 (FA 0, **stress FA 82**) | all-pairs rise, no screen: 93 (FA 0, **stress FA 82**) |
| 0.009 | ladder R0, 95 % screen: 50 (FA 1, stress 1) | all-pairs rise, no screen: 61 (FA 0, stress 66) |
| 0.018 | ladder R0, 95 % screen: **22** (FA 1, stress 0) | ladder R0, 95 % screen: **31** (FA 1, stress 0) |

- **DR5 can decide a slight boost (>= 80 with FA <= 5 at tau 0.018): canonical NO, alt NO.** It would still be NO if the
  scatter halved. With no scatter at all, the rule gives YES for alt only, through the unscreened all-pairs rise. That
  design is not robust: under the stress companion model, companions alone fake its rise in 82 of 100 skies. DR4CP1's data
  slope (+1.2) is about three times what its companion model gives, so the data's contamination looks more like the stress
  model.
- **The robust design** keeps its false alarm low under both companion models. It is the DR4CP1 ladder on a DR5 sample
  with a 95 % companion screen: 58 / 64 at tau 0, 50 / 56 at tau 0.009, 22 / 31 at tau 0.018.
- Why the clean set and the screened all-pairs rise lose: DR4CP1's companion model gives half the pairs a companion. A
  screen therefore removes about half the sample (sigma 0.0078 to 0.011), and the clean set is small (about 3,400 pairs). The
  ladder gains because the screen shrinks the extrapolation to zero contamination (sigma(R0) 0.020 to 0.010).
- Direction test: not forecast (the sky machinery returns only the scalar vtilde).

## Before DR5: a ground-based screen (PROVISIONAL)

- The ladder with DR4 errors and a ground screen of all U + V pairs gives the same power as DR5 with a screen: 46 / 55 at
  80 % efficiency, 56 / 61 at 95 % (tau 0). DR5's errors add almost nothing. **The screen does the work, and a ground screen
  could do it before DR5 if it covered every pair.** That is about 49,600 pairs, or 99,000 stars.
- A rise in screened pairs alone (S2) at 3 sigma needs 59,000-100,000 screened pairs for 50 % detection (80 / 95 %
  screen, alt / canonical). For 80 % detection it needs 97,000-165,000. That is more than U + V hold (49,600). The clean
  set alone would need 28,000-39,000 pairs at 50 % detection, against the 3,400 it holds. **At tau 0.018 no number of
  pairs is enough**: tau / sqrt(2) = 0.0127 exceeds the 0.008-0.012 that a 3-sigma TP6-size rise needs.
- Order-of-magnitude cost (PROVISIONAL per-target times): imaging (AO or speckle) at about 2-3 min per star comes to about
  3,000-5,000 h for 99,000 stars. RVs of two or more epochs per star are about 200,000 spectra. At about 20 min each on a
  single-object spectrograph that is of order 10^4-10^5 h. The pairs lie about 1.2 per square degree, so they could only be
  covered as a sub-programme of a multi-object survey, or by cross-matching existing survey RVs. Screening only the cleanest,
  brightest pairs (a few thousand) cannot reach 3 sigma on the rise by itself.

## In plain words

Will DR5 settle whether the separation rise in clean pairs is a slight boost? In these mock skies, no. Its longer baseline
shrinks the astrometric errors, but those errors are not what limits the test. The limits are the number of pairs, the
hidden companions, and an unexplained scatter between samples. A strong companion screen, from DR5's epoch data or from
the ground, roughly halves the error of the zero-contamination rise. That lifts the chance of seeing a true slight boost
from about 1 in 5 to about 3 in 5. With the sample-to-sample scatter DR4 showed, it falls back to 1 in 4 or 1 in 3. The
one statistic that looks powerful without a screen, the rise over all pairs, is also the one that companions can fake. So
the deciding input is not DR5's precision. It is a companion census and an understanding of the scatter between samples.

## PROVISIONAL assumptions (from memory, bracketed)

1. Baseline 10.5 yr against 5.5 yr: parallax errors x 0.72 (0.65-0.80), proper-motion errors x 0.38 (0.30-0.50). Run at
   central and weak ends; the difference is within skies-to-skies noise.
2. Growth at the same cuts: U x 1.05 (1.00-1.10), V x 1.20 (1.00-1.40), applied as variance / g and sky deviations /
   sqrt(g). The template population is DR4's own pairs.
3. The screen efficiency is a design input (50 / 80 / 95 %), not a prediction of DR5's NSS, epoch astrometry or RVS. Long
   periods and faint companions are the hardest cases. The screen has no false positives here.
4. Acceleration and orbital averaging effects are folded into the screen efficiency.
5. One companion model (DR4CP1's: half the pairs, RUWE-linked, x sqrt(1.26), 0.100 km/s per axis), plus one stress variant
   (0.200 km/s). Neither tracks faintness.
6. tau 0.018 (DR4 U against V) and 0.009 (halved), with its cause unknown.
7. Ground-screen times are rough per-target figures, not instrument calculations.

## Caveats (all)

- Twin P fails for the ladder (D-F1-01): with a perfect screen its fit runs away and its false alarm is 8-9 of 100.
- The twin skies carry sky scatter only while the fits use the data-bootstrap errors, as in DR4CP1 (the gate needs this).
  Bin weights are DR4CP1's data weights in every scenario. The scenario errors are DR4's data errors times the scenario's
  sky-variance ratio. The clean2 errors use the clean set's data-to-sky ratio (V 2.2-2.5).
- The DR5 sample is DR4's pairs with scaled errors. New pairs, better angular completeness and new failure modes in DR5
  are not modelled. Cuts 12 and 15 are not applied (as in DR4CP1).
- tau offsets are drawn into the skies and also carried in the fits, which is more pessimistic than DR4TS1 (errors only).
- 100 skies per cell: counts carry about +- 5 binomial noise near 50.
- Statistical errors only. The registered gamma-hat rows of the DR5 pre-registration are not re-forecast here.

## Files

`FROZEN_CRITERIA.md` (7824e80964); `dr5f1_skies.py`, `dr5f1_power.py/.out/.json`, `DEPARTURES.md` (b6d97dd0a0); this file;
`DRAFT_DR5_ADDENDUM.md`. Sample V is DR4UX1's `ux1_sample_V.csv` from the session scratch; its sha256 (f1e214a6...) equals
the hash recorded in DR4UX1's `ux1_build.json`. Skies are in the session scratch, not in git. Compute: 12 sky jobs, 3
workers, about 3 min; power about 13 min.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. No registered label changes.
