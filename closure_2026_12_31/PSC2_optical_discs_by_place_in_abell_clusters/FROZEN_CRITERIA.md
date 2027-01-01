# PSC2, frozen page: do disc galaxies in 35 Abell clusters turn slower by where they sit and how fast they move? (optical rotation speeds)

Written and committed on 31 December 2026, alone, before any width of these galaxies was read. Information only; it adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. The two footings, canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), are graded apart and never pooled. Cold dark energy, never a particle.

## Why

PSC1 (same day) split real gas discs inside clusters by place and by speed along the line of sight: 484 ALFALFA discs, 89 of them in Virgo, 395 in 30 other clusters. Its words: the law with no outside field NOT SEEN TO FAIL (FRAGILE), the cluster's own field acting on the galaxy RULED OUT (FRAGILE), ownership and history RULED OUT by a hair (FRAGILE). Its discs were picked by hydrogen and its speeds were radio line widths. This page asks the same question of a different sample: optical rotation speeds of disc galaxies in Abell clusters, picked by their light, with their own measured sizes. The three readings and the forecast rules are PSC1's, unchanged.

## The three readings, as lines

For each galaxy the miss e is: log of its rotation speed at the optical radius (half the authors' corrected width, Wcor / 2) less the speed our law gives its stars there. The stars are a thin exponential disc (Freeman 1970) with the measured scale length Rd and I-band light at the cluster's distance, mass-to-light 1 in I (the Sun at 4.08 mag), seen at the authors' optical radius Ropt (the radius holding 83 per cent of the light; middle 3.18 Rd, 12 kpc). e < 0: the galaxy turns slower than the law.

1. **The law with no outside field:** no trend of e with place or with speed along the line of sight.
2. **The cluster's own field acting on the galaxy:** forecast P2 for each galaxy, PSC1's rule applied at the optical radius: the boost of Chae and Milgrom (2022, eq. 15) with the law's own nu, in place of nu; the cluster's whole pull (NFW, concentration 4) turned into the Newtonian pull the law needs (the actual-field reading Carl chose for the Milky Way on 12 November); where along the line of sight a galaxy is: PLAIN, galaxies crowd like an NFW of concentration 3 out to 2.5 r200.
3. **Ownership and history, the cold field stripped:** forecast P3 = s L, with L the full loss (Newton on the stars against the law, at the optical radius) and s the share of galaxies that have passed the middle, read from Pi = (R / r200)(|dv| / spread): PLAIN 0.6 for Pi under 0.1, 0.3 for 0.1 to 0.4, 0.1 over 0.4. These shares are PSC1's, set by hand from memory; they are not measured here.

**What they forecast for these galaxies** ([forecast.out](forecast.out); canonical / alt):
| | inside 1 r200 (middle) | R under 0.5 r200 (mean) | 2 to 3 r200 (mean) | Pi under 0.1 (mean) | Pi over 0.4 (mean) |
|---|---|---|---|---|---|
| reading 1 | 0 | 0 | 0 | 0 | 0 |
| reading 2, PLAIN | -0.030 / -0.028 | -0.064 / -0.061 | -0.001 / -0.001 | | |
| reading 3, PLAIN | -0.029 / -0.031 | | | -0.131 / -0.140 | -0.020 / -0.022 |

Own ordinary pull at the optical radius: middle 0.28 / 0.23 a0 (10 and 90 per cent 0.10 and 0.61 canonical). Full loss L: middle -0.195 / -0.211 dex. P2 and P3 correlate by +0.46; P2 with brightness by -0.32 (fainter galaxies, weaker own pull, more loss).

## Data and sample ([count.out](count.out))

- **Galaxies:** Dale and others (1999, AJ 118, 1468), VizieR J/AJ/118/1468, tables 4 and 5: 341 galaxies in 35 Abell clusters, corrected widths (314 from optical rotation curves, 27 from 21 cm), tilts, I-band magnitudes with all corrections (mcor), scale lengths, optical radii. Fetched on 31 December with Carl's yes, 114 kB, from the VizieR mirror in South Africa (the main CDS servers were down; the ReadMe with the column footnotes was not fetched). The program throws the five width columns away on reading unless it is told to read; count, forecast, known and power never read them.
- **Clusters with hot gas:** PSC1's list and rule, unchanged (eRASS1 of Bulbul and others 2024, M500 over 5e13 Msun, redshifts not photometric, and the zones lane's well-known clusters by name; nearer than z = 0.065). A galaxy belongs to the nearest cluster within 3 r200 on the sky and 3 spreads of speed, and is put at its distance. The authors' own cluster labels are not used.
- **Kept:** tilt 45 to 90 degrees, a magnitude, a scale length and an optical radius: 161 galaxies. **21 of them are PSC1's own discs** (within 20 arcsec and 300 km/s) and are **left out**, so the two samples share no galaxy. **MAIN: 140 galaxies in 23 clusters** (Abell 2147 16, Abell 2063 15, Abell 2151 14, Abell 496 9, the eRASS1 cluster at Abell 2877 8, Abell 2256 8, ...). Within 1 r200 91, 1 to 2 r200 38, 2 to 3 r200 11. Pi under 0.1: 9; 0.1 to 0.4: 41; over 0.4: 90. I-band absolute magnitude middle -21.95 (10 and 90 per cent -23.30, -20.53); star mass middle 10^10.41 Msun.
- The other 180 galaxies lie in clusters without a mass in the list, or farther out than 3 r200 or 3 spreads; they are not read.

## The reading (one robust fit)

e = c + cM (M_I + 21) + b2 P2 + b3 P3, robust (Huber, the Virgo lane's `rob`). Reading 1: b2 = b3 = 0; reading 2: b2 = 1; reading 3: b3 = 1. The offset c is free, so a common factor in the widths (the footnotes were not fetched), the mass-to-light ratio or lost gas cannot fake or hide a trend; the brightness slope cM is free, so a trend of the law's miss with light cannot either (it takes part of reading 2's signal, which the errors carry).
**There is no mean test.** No field sample measured the same way is on disk, so the middle of e says nothing here; only the trends are read.
**Errors:** 300 made-up samples, each galaxy's miss drawn with the scatter the fit measures on the real misses, plus one offset for each cluster drawn with the spread of the clusters' offsets that the authors published (J/AJ/118/1489: 0.105 mag, 0.0137 dex at 7.68 mag per dex, the I-band template slope of Giovanelli and others 1997, from memory).

## Lines (each footing on its own)

For reading 2 and reading 3 each:
- **RULED OUT:** b + 3 errors < 1.
- **HARD PRESSED:** b + 2 errors < 1.
- **SEEN:** b - 3 errors > 0 and b within 2 errors of 1. **A LOSS, NOT AS FORECAST:** b - 3 errors > 0 and b more than 2 errors from 1.
- **CANNOT TELL:** anything else.

For reading 1: **NOT SEEN TO FAIL** if |b2| < 3 errors and |b3| < 3 errors; else **PRESSED**.

**FRAGILE** if a row of the data changes a word: mass-to-light 0.6, mass-to-light 1.5, ordinary matter 1.3 times the stars, optical radius 3.2 Rd in place of the measured one, optical widths only, tilt 60 to 85, within 2 r200 only, the clusters PSC1 also used left out, PSC1's own discs kept in, no brightness term, an offset for each cluster in place of one offset, a term in the galaxy's own pull (guards against a miss of the law that follows own pull and would pass for reading 2).
**Rows of the forecast** say which forms a word holds for and do not make it fragile: reading 2 with galaxies spread farther (KIND: NFW of concentration 1.5 out to 3.5 r200) and reading 3's shares halved (KIND: 0.3 / 0.15 / 0.05); the cluster's ordinary matter alone as the source (whole pull / 6.41, Newtonian); the whole pull put in as if Newtonian; Chae and others' 2020 form in place of the 2022 one; cluster concentration 7.

## Known answers, checked first (no width read)

- **K1:** with no outside pull both forms give the law exactly; an outside pull never speeds a disc up by more than 0.001 dex; Newton alone is slower at every own pull. [known.out](known.out): PASS (difference 0; largest -6e-10).
- **K2:** the pull in the plane of a thin exponential disc at 2.2 Rd, worked out apart in SI as a sum over rings (potential by elliptic integrals), agrees with Freeman's formula within 0.5 per cent. PASS (ratio 1.0008).
- **K3:** the pull of Abell 2147 at r200, worked out apart in SI, agrees with the program within 1 per cent. PASS (0.9997; 0.36 a0 canonical).
- **K4:** in made-up samples, a forecast put in comes back: the mean b over 300 samples lies within 0.3 errors of 0 with nothing put in, and within 0.3 errors of 1 with reading 2 or reading 3 put in. [power.out](power.out): PASS (b2 +0.001 and +1.001; b3 -0.013 and +0.987, canonical).
- **K5:** my absolute magnitudes (mcor at the cluster's distance, H0 = 70) less the authors' Mcor have their middle within 0.10 of -0.775 (their magnitudes are M - 5 log h). PASS (-0.743, robust spread 0.064).
If a known answer fails at the reading, the word is NOT EVALUABLE.

## Sabotage

**M1:** reading 2's PLAIN forecast is added to the real misses and the fit is run again. b2 must rise by 0.70 or more (a linear fit gives 1.0). If it does not, the reading does not count.

## How sharp it is ([power.out](power.out), with the published scatter, before any width is read)

The authors' own scatter of galaxies about their template is 0.34 mag (middle of 52 clusters), 0.045 dex in width. With it:
- Errors: b2 0.134 / 0.136, b3 0.154 / 0.144. With 1.5 times that scatter: 0.19 to 0.21. The rows: 0.12 to 0.16.
- If the law is kept: reading 2 PLAIN and reading 3 PLAIN are each RULED OUT in 300 of 300 made-up samples, on both footings.
- If reading 2 PLAIN is true it is SEEN in 281 / 280 of 300; if reading 3 PLAIN is true, in 288 / 288.
- Reading 2 KIND, if true, gives b2 = 0.93; reading 3 KIND gives b3 = 0.49 +- 0.15 (three errors from 0).
The words at the reading use the scatter the fit measures on the real misses, not the published one. The law's speed at the optical radius from light and size alone will likely miss by more than the authors' template does, so the real errors will likely be larger; if they are twice the published ones, reading 2 and reading 3 can be RULED OUT only if b lies under about 0.2.

## What this page cannot say

- **No mean test.** RULED OUT here rests on the trend alone; PSC1's RULED OUT needed the mean too. So a RULED OUT here is weaker than PSC1's.
- **The optical radius is the inner disc.** The outside pull matters less there than for radio widths from the outer gas; the forecasts are worked out at that radius, so they carry this, but the test reaches less far out than PSC1's.
- **Light picks the galaxies, and the speeds come from ionised gas.** A galaxy stripped of its gas forms fewer stars and fades in the emission line; its rotation curve may stop short of the optical radius and be carried out to it by the authors' fit. So a narrowed width can come from stripping, and a SEEN for reading 3 (or 2) could be gas. The safe kind of answer is no loss.
- **Ordinary halos:** as on PSC1's page, reading 1 or reading 3 here is no win over ordinary halos; only reading 2 would tell the law from halos.
- **The galaxy is a thin exponential disc of stars** with one mass-to-light ratio; bulges and gas are left out (rows cover mass-to-light and gas). Reading 2 is the law with the usual estimate of an outside field, not form B's own field equation for a disc in a cluster. For a galaxy other than the Milky Way the record has not decided which outside pull goes in; the rows show the three.
- Where a galaxy is along the line of sight is assumed, not measured. Cluster masses come from eRASS1's X-ray scaling or, by name, from the spread (from memory of the literature), as in PSC1.
- 27 widths are from 21 cm, which measures the flat part, not the optical radius; a row leaves them out.

## Not blind

No width of these 341 galaxies has been read for this page; I have read their positions, speeds, tilts, magnitudes and sizes. The read, mutate and grade parts were tried on made-up widths in a scratch copy, outside this folder, to be sure they run; no real width went in. But:
- **PSC1's words are known to me,** and so is the Virgo lane's lean (Virgo's discs a little fast). The 21 galaxies the two samples share are left out here.
- **The authors looked at this themselves.** From memory, without rereading, the Tully-Fisher work on these clusters (Giovanelli and others 1997; Dale and others 1999) found the residuals of cluster galaxies to depend little, if at all, on distance from the cluster's middle. If so, a trend of the size reading 2 or 3 forecasts is unlikely here.
- The spread of the clusters' offsets and the scatter about the template, used for the errors, are the authors' published numbers for these clusters.

## What I expect

Reading 2 (main form): RULED OUT 0.6, HARD PRESSED 0.2, CANNOT TELL 0.1, SEEN or a loss 0.1. Reading 3 (PLAIN): RULED OUT 0.5, HARD PRESSED 0.2, CANNOT TELL 0.15, SEEN or a loss 0.15. Reading 1: NOT SEEN TO FAIL 0.65.

## Files

`psc2.py count | forecast | known | power` (run before this page; no width read), `read`, `mutate`, `grade` (after it). Outputs: `count.out`, `forecast.out`, `forecast.json`, `known.out`, `power.out`; later `read.out`, `read.json`, `mutate.out`, `mutate.json`, `grade.out`, `galaxies_<footing>.csv`. Beside lines, information only: PSC1's b2 and b3 next to these (never pooled), and for the 21 shared galaxies the authors' widths against ALFALFA's.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
