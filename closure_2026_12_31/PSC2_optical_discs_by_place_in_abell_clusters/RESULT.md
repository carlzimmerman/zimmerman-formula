# PSC2 result: disc galaxies in 23 Abell clusters do not slow down where the cluster pulls hardest, nor by time since infall, in optical rotation speeds; no row shakes a word

**Words, the same on both footings: the law with no outside field NOT SEEN TO FAIL; the law with the cluster's own field acting on the galaxy RULED OUT; the cold field stripped with time since infall RULED OUT. No row of the data changes any word, and every form of the forecast gives the same word.** This is the same answer as PSC1's, from a sample that shares no galaxy with it, picked by light rather than by hydrogen, and measured with optical speeds at the optical radius rather than radio line widths. PSC1's three words were FRAGILE; none of these is. Reading 3's margin rests mostly on 9 galaxies and narrows when the errors come from resampling galaxies (below).

[Frozen page](FROZEN_CRITERIA.md) 0696622a48, alone, before any width was read; program, forecasts, known answers and sharpness d729cd72ec, before the reading. Not reviewed by a second reader; one program. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Cold dark energy, never a particle.

## What was read

140 disc galaxies of Dale and others (1999, AJ 118, 1468) within 3 r200 on the sky and 3 spreads of speed of a cluster with hot gas (PSC1's list and rule), in 23 clusters (Abell 2147 16, Abell 2063 15, Abell 2151 14, ...); PSC1's own 21 discs left out. Each galaxy's miss: log of its rotation speed at the optical radius (half the authors' corrected width) less the speed our law gives its stars there (thin exponential disc of its measured scale length, I-band light at the cluster's distance, mass-to-light 1). One robust fit, e = c + cM (M_I + 21) + b2 P2 + b3 P3, where P2 and P3 are each galaxy's forecast under reading 2 and reading 3 (PSC1's rules, at the optical radius). No mean test: there is no field sample measured the same way.

## The numbers ([read.out](read.out), [grade.out](grade.out))

| canonical / alt | read | reading 1 asks | reading 2 asks | reading 3 asks |
|---|---|---|---|---|
| b2, trend with the cluster's pull at the galaxy's place | **-0.04 +- 0.14 / -0.04 +- 0.14** | 0 | 1 | 0 |
| b3, trend with time since infall (place and speed) | **-0.02 +- 0.15 / -0.01 +- 0.14** | 0 | 0 | 1 |
| scatter of the misses about the fit | 0.050 / 0.050 dex | | | |

- **Reading 2 is out:** b2 lies 7 errors under 1 on both footings, and its sign leans the other way, within one error. Put simply: galaxies within half of r200 are slower than those beyond r200 by only -0.010 +- 0.011 dex, where reading 2 forecasts -0.060 ([check_resample.out](check_resample.out)).
- **Reading 3 is out:** b3 lies 7 errors under 1 with the page's errors.
- **Sabotage M1 bites:** with reading 2's forecast put into the real misses, b2 rises by +1.00 on both footings (line +0.70), and the words turn to reading 2 SEEN ([mutate.out](mutate.out)).
- Known answers K1 to K5 all passed before the reading ([known.out](known.out), [count.out](count.out), [power.out](power.out)).
- The scatter of the misses, 0.050 dex, is close to the 0.045 dex of the authors' own template, and the brightness slope is small (+0.03 dex of speed per dex of light). So the law, given only light, size and one mass-to-light ratio, with a free offset and that small slope, tracks these speeds nearly as closely as the authors' fitted Tully-Fisher line does. (The offset is no mean test, because mass-to-light 1 was put in.)

**Forms of the forecast** (they do not make a word fragile): reading 2 is RULED OUT with galaxies spread farther along the line of sight (KIND, b2 -0.05 +- 0.15), with the cluster's ordinary matter alone as the source (the smallest forecast, b2 -0.11 +- 0.27 / -0.08 +- 0.26), with the whole pull put in as if Newtonian, with Chae and others' 2020 form, and with clusters of concentration 7. Reading 3 with its shares halved (KIND) is RULED OUT too (b3 -0.04 +- 0.30 / -0.02 +- 0.28).

**Rows of the data** (none changes a word; b2 and b3 on canonical, alt within 0.03 of these):
| row | galaxies | b2 | b3 | words 1 / 2 / 3 |
|---|---|---|---|---|
| MAIN | 140 | -0.04 +- 0.14 | -0.02 +- 0.15 | NOT SEEN TO FAIL / RULED OUT / RULED OUT |
| mass-to-light 0.6 | 140 | +0.00 +- 0.10 | -0.02 +- 0.13 | same |
| mass-to-light 1.5 | 140 | -0.12 +- 0.18 | -0.02 +- 0.17 | same |
| ordinary matter 1.3 x stars | 140 | -0.09 +- 0.16 | -0.02 +- 0.16 | same |
| optical radius 3.2 Rd | 140 | -0.06 +- 0.14 | -0.03 +- 0.15 | same |
| optical widths only | 127 | -0.05 +- 0.14 | -0.06 +- 0.14 | same |
| tilt 60 to 85 | 102 | +0.02 +- 0.15 | -0.04 +- 0.17 | same |
| within 2 r200 | 129 | -0.09 +- 0.16 | -0.04 +- 0.16 | same |
| clusters PSC1 also used left out | 85 | -0.18 +- 0.16 | +0.01 +- 0.17 | same |
| PSC1's discs kept in | 161 | -0.03 +- 0.14 | +0.05 +- 0.14 | same |
| no brightness term | 140 | +0.02 +- 0.14 | +0.08 +- 0.16 | same |
| an offset for each cluster | 140 | -0.03 +- 0.20 | +0.03 +- 0.20 | same |
| a term in own pull | 140 | +0.02 +- 0.15 | -0.01 +- 0.16 | same |

## Checked as hard as a win (after the reading, not on the page; [check_resample.py](check_resample.py))

- **Errors by resampling.** For b2, resampling whole clusters or single galaxies gives +- 0.14 to 0.16, the same as the page's made-up samples: reading 2 stays out by 6 or more errors. For b3 the resampled errors are larger: +- 0.21 to 0.22 by clusters, +- 0.27 to 0.29 by galaxies. Reading 3 still passes the page's line with them (b3 + 3 errors = 0.85 / 0.80 by galaxies, under 1), but out by 3.5 to 3.8 errors, not 7.
- **Where reading 3's lever is.** Its forecast is largest for the 9 galaxies with Pi under 0.1 (early infall by PSC1's rule, the share 0.6). Those 9 alone are slower than the rest by -0.023 +- 0.055 dex, where reading 3 forecasts -0.098 to -0.105: on their own they cannot tell. Without them the fit gives b3 = -0.42 / -0.37: the galaxies with Pi from 0.1 to 0.4 are not slower than those above 0.4 (middle misses +0.012 and +0.005).
- **The widths.** For the 21 galaxies that are in both samples, the authors' corrected optical widths and ALFALFA's radio widths (over 1 + z and the sine of the tilt) agree: middle -0.018 dex, robust spread 0.031.

## Beside PSC1 and the Virgo lane (information only; never pooled)

- **PSC1** (484 ALFALFA discs, radio widths): b2 +0.11 +- 0.12 / +0.14 +- 0.13 and b3 +0.11 +- 0.11 / +0.09 +- 0.10. Here b2 and b3 lie 0.6 to 1.0 combined errors from those, on the low side. Both find no trend; neither leans toward a loss.
- **The Virgo lane of 28 December** (55 ALFALFA discs in Virgo, CANNOT TELL canonical, HARD PRESSED alt) has no counterpart here: Dale's clusters lie at 5,600 to 17,800 km/s and include no Virgo galaxy. PSC1's words were made fragile by its Virgo-only row among others (tilt, the guard, the other clusters alone on alt); PSC2, with no Virgo, gives the same words with no row changing them.

## What it means

Two samples of real disc galaxies in clusters, with no galaxy in common, picked one by hydrogen and one by light, with speeds from the outer gas in one and from ionised gas at the optical radius in the other, give the same answer. Galaxies in clusters do not turn slower where the cluster's pull is strongest, as the law with the usual estimate of an outside field forecasts, in any of the forms tried. They show no loss that follows time since infall, as far as place and speed can tell it. The law with no outside field is not seen to fail. Here the answer holds in every row of the data.

As on PSC1's page: the absence of reading 2 is what tells the law from ordinary halos, and it points the way halos do (no outside field felt). A law whose galaxies feel the cluster's field as the usual estimate says is not what these galaxies do; the law with no outside field is. Which of these the full theory is stays open on the record; this lane adopts nothing.

## What this cannot say

- No mean test: whether cluster galaxies as a whole turn as fast as field galaxies is not read here (PSC1's mean test, S = +0.019 +- 0.023, is the record's answer to that).
- The optical radius is the inner disc; the test reaches less far out than radio widths do. The forecasts are worked out at that radius.
- Light picks these galaxies and ionised gas gives their speeds; stripped galaxies fade and may be missing or carried out to the optical radius by the authors' fit. The early-infall end is thin (9 galaxies), and the authors' own studies of these residuals against distance from the cluster's middle were known in outline before the reading (see the page).
- The galaxy is a thin disc of stars with one mass-to-light ratio; cluster masses come from eRASS1's scaling or, by name, from the spread. Where a galaxy lies along the line of sight is assumed.
- Reading 2 is the law with the usual estimate of an outside field, not form B's own field equation for a disc in a cluster.

## Files

`psc2.py count | forecast | known | power` (before the reading), `read`, `mutate`, `grade`; `check_resample.py` (after the reading, not on the page). Outputs: `count.out`, `forecast.out`, `forecast.json`, `known.out`, `power.out`, `read.out`, `read.json`, `mutate.out`, `mutate.json`, `grade.out`, `check_resample.out`, `galaxies_canonical.csv`, `galaxies_alt.csv`. Data: `_external_data/psc1_dale1999_2026_12_31/` (not in the repository; VizieR J/AJ/118/1468 and J/AJ/118/1489, 114 kB).

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
