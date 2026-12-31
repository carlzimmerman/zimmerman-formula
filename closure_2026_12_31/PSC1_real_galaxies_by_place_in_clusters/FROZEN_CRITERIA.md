# PSC1, frozen page: do real gas discs inside clusters turn slower by where they sit and how fast they move?

Written and committed on 31 December 2026, alone, before any line width of a disc near a cluster was opened. Information only; it adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. The two footings, canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10), are graded apart and never pooled. Cold dark energy, never a particle.

## Why

The record's lanes on galaxies inside clusters (GIC1 to GIC3, LTS1 to LTS3, LTF1, KHR1) run our own rules on model galaxies. Real cluster galaxies were read three times, each time only as an average: 55 small discs in Virgo against the local action of kappa_1000 (they turn 0.04 to 0.06 dex faster than their like), 52 discs in clusters with hot gas in the zones lane (+0.001 +- 0.008 dex), and MaNGA's galaxies in DHC1 (mass inside the half-light radius +0.011 +- 0.009 dex). **No lane has split real cluster galaxies by where they sit and how fast they move along the line of sight.** That split tells apart three readings of where the extra pull of a galaxy comes from.

## The three readings, as lines

For each disc the shortfall e is: log of its line width (W50, divided by 1 + z) less the width our law gives its own stars and hydrogen (OPD1's builder, seen at its tilt), less the middle of the same for its 150 likest far discs (stars, hydrogen, tilt). e < 0: the disc turns slower than the law and its like.

1. **The law with no outside field:** e = 0 everywhere. No trend with place or with speed along the line of sight.
2. **The law with the cluster's own field acting on the galaxy:** each disc loses what the cluster's pull at its place asks for, the same for every disc at that pull, however long it has been there. Forecast P2 for each disc: the line built with the boost of Chae and Milgrom (2022, eq. 15) with the law's own nu, in place of nu. The cluster's pull is its whole pull (NFW, concentration 4), turned into the Newtonian pull the law needs (e_N nu(e_N) = g/a0, the actual-field reading Carl chose for the Milky Way on 12 November). Where along the line of sight a disc is: PLAIN, discs crowd like an NFW of concentration 3 out to 2.5 r200.
3. **Ownership and history, the cold field stripped:** the shortfall follows time since infall. A disc that has passed the middle has lost its cold field and turns by Newton on its ordinary matter alone (full loss L, from the same builder); a disc on first infall keeps it. The time since infall is read from place and speed together, Pi = (R / r200) (|dv| / spread) (as Noble and others 2013, from memory): low Pi, early infall. Forecast P3 = s L with the share s of discs that have passed the middle: PLAIN 0.6 for Pi under 0.1, 0.3 for 0.1 to 0.4, 0.1 over 0.4. These shares are mine, set by hand from memory of simulation work on such zones; they are not measured here.

**What they forecast for these discs** ([forecast.out](forecast.out); canonical / alt, middle of all discs within 1 r200 on the sky):
| | inside 1 r200 | R under 0.5 r200 | 2 to 3 r200 | Pi under 0.1 | Pi over 0.4 |
|---|---|---|---|---|---|
| reading 1 | 0 | 0 | 0 | 0 | 0 |
| reading 2, PLAIN | -0.059 / -0.055 | -0.113 / -0.110 (mean) | -0.007 / -0.005 | | |
| reading 3, PLAIN | -0.033 / -0.035 | | | -0.162 / -0.172 (mean) | -0.029 / -0.030 (mean) |

Full loss L (Newton on ordinary matter against the law): middle -0.290 / -0.308 dex. P2 and P3 correlate by +0.28 only, so the two can be told apart: reading 2 follows place alone, reading 3 place and speed together.

## Sample ([count.out](count.out))

- **Discs:** ALFALFA (Haynes and others 2018), code 1, star masses (Taylor) and axis ratios of Durbala and others (2020), as the Virgo lane of kappa_1000 reads them; tilt 45 to 85 degrees; 10^8.5 to 10^11 Msun of ordinary matter (stars + 1.33 hydrogen). The guard of the far discs (the hydrogen would still be seen if the line were 0.2 dex broader than the law asks) is put on the cluster discs too.
- **Clusters with hot gas:** the zones lane's list (eRASS1 of Bulbul and others 2024, M500 over 5e13 Msun, and its well-known clusters by name), nearer than z = 0.065, **eRASS1 clusters with only a photometric redshift left out** (their speed along the line of sight would be noise). DHC1's list from redshifts alone is not used (it is false nearby). **Virgo:** ALFALFA's own members at Virgo's distance (16.5 Mpc, within 12 degrees of M87), r200 1.46 Mpc, mean speed 1,100 km/s and spread 750 km/s (rounded, from memory of the literature).
- **In a cluster:** within 3 r200 on the sky and 3 spreads of speed of the nearest cluster, put at the cluster's distance. **484 discs:** 89 in Virgo, 395 in 30 other clusters (Coma 84, Abell 1367 79, Abell 2147 28, ...). Within 1 r200 103, 1 to 2 r200 174, 2 to 3 r200 207. Pi under 0.1: 32; 0.1 to 0.4: 81; over 0.4: 371.
- **Far discs:** the Virgo lane's, more than 4 r200 from every cluster with hot gas, 15 to 100 Mpc, not near Virgo: 4,452.

## The reading (one robust fit, as the Virgo lane's)

e = c + b2 P2 + b3 P3, robust (Huber, the Virgo lane's `rob`). Reading 1: b2 = b3 = 0; reading 2: b2 = 1; reading 3: b3 = 1. The offset c is free, so a common shift (Virgo's distance, lost gas) cannot fake or hide a trend.
Beside it, the mean test: S = middle of e within 1 r200, against each reading's forecast of S. Its error adds 0.022 dex for distances and lost gas, as the zones lane.
Errors: 300 made-up cluster samples in which each cluster disc is replaced by one of its 25 likest far discs (the law kept, no cluster).

## Lines (each footing on its own)

For reading 2 and reading 3 each:
- **RULED OUT:** b + 3 errors < 1, and S lies more than 2 errors above the reading's forecast of S.
- **HARD PRESSED:** one of the two: b + 3 errors < 1, or S more than 3 errors above the forecast.
- **SEEN:** b - 3 errors > 0 and b within 2 errors of 1. **A LOSS, NOT AS FORECAST:** b - 3 errors > 0 and b more than 2 errors from 1.
- **CANNOT TELL:** anything else.

For reading 1: **NOT SEEN TO FAIL** if |b2| < 3 errors, |b3| < 3 errors and |S| < 3 errors; else **PRESSED**.

**FRAGILE** if a row of the data changes a word: the other width (W20), star masses of McGaugh, Virgo alone, the other clusters alone, from 10^9 Msun, tilt 60 to 85, no guard on the cluster discs, within 2 r200 only.
**Rows of the forecast** say which forms a word holds for and do not make it fragile: reading 2 with discs spread farther (KIND: NFW of concentration 1.5 out to 3.5 r200, and reading 3's shares halved, 0.3 / 0.15 / 0.05), the cluster's ordinary matter alone as the source (whole pull / 6.41, Newtonian), the whole pull put in as if Newtonian, Chae and others' 2020 form (OPD1's c20) in place of the 2022 one, Virgo 1.1e14 or 6.4e14 Msun, cluster concentration 7.

## Known answers, checked first (no width of a cluster disc opened)

- **K1:** with no outside pull both forms give the law exactly; Newton alone narrows every built line; an outside pull never widens one by more than the builder's own noise of 0.001 dex. [known.out](known.out): PASS (difference 0; largest widening 7e-5).
- **K2:** Virgo's pull at r200, worked out apart in SI, agrees with the program within 1 per cent. PASS (ratio 0.9997; 0.25 a0 canonical).
- **K3:** the Virgo lane's own cuts give its 55 discs within 1.46 Mpc. PASS (55).
- **K4:** in made-up samples (far discs read as cluster discs) the fit gives b2 and b3 within 0.15 of 0 with nothing put in, b2 within 0.2 of 1 with reading 2 put in, b3 within 0.2 of 1 with reading 3 put in, and the other b within 0.3 of 0. [power.out](power.out): PASS (0.06 / 0.02; 1.06; 1.02).
- **K5:** the far discs' own shortfall has its middle within 0.005 of 0. PASS (-0.0006 / -0.0005).
If a known answer fails at the reading, the word is NOT EVALUABLE.

## Sabotage

**M1:** reading 2's PLAIN forecast is added to the real shortfalls and the fit is run again. b2 must rise by 0.70 or more (a linear fit gives 1.0). If it does not, the reading does not count.

## How sharp it is ([power.out](power.out), far discs only)

Errors: b2 0.12 / 0.13, b3 0.11 / 0.10, S 0.008 (0.023 with the common 0.022).
- If the law is kept: reading 2 PLAIN is RULED OUT in 285 / 274 of 300 made-up samples (else HARD PRESSED); reading 3 PLAIN HARD PRESSED in 274 / 257 and RULED OUT in 26 / 43 (its mean test is weak against the common 0.022).
- If reading 2 PLAIN is true it is SEEN in 283 / 284 of 300; if reading 3 PLAIN is true, in 288 / 288.
- Reading 3 KIND, if true, gives b3 = 0.52 +- 0.11: four to five errors from 0.

## What this page cannot say

- **Hydrogen picks the galaxies.** A galaxy that has passed the middle of a cluster has mostly lost its gas and is missing from an ALFALFA sample. Reading 3 is tested only on discs that still hold gas; only 32 discs have Pi under 0.1.
- **Stripped gas narrows a line,** which looks like a loss of pull. So a SEEN for reading 3 (or 2) could be gas, and so could a part of it. The safe kind of answer is no loss.
- **Ordinary halos:** a galaxy that keeps its halo keeps its speed (reading 1's pattern), and one that loses its halo to the tide past the middle slows (reading 3's pattern). So reading 1 or 3 here is no win over ordinary halos. Only reading 2 would tell the law from halos, which feel no outside field.
- **Reading 2 is the law with the usual estimate of an outside field** (Chae and Milgrom's fit to the full equations). Form B's own field equation for a disc in a cluster's pull is not solved here. For a galaxy other than the Milky Way the record has not decided which outside pull goes in; the rows show the three readings.
- Where a disc is along the line of sight is assumed, not measured. Cluster masses come from eRASS1's X-ray scaling, by name from memory of the literature (via the spread), Virgo's mass from memory (rows 1.1e14 to 6.4e14).
- Line widths, not curves: one speed for each disc, from its flat part.

## Not blind

No width of a disc within 3 r200 of a cluster has been opened for this page. But the averages are known: my 52 Virgo discs within r200 are 52 of the Virgo lane's 55, which turn 0.04 to 0.06 dex fast; and the zones lane's 52 disc entries in clusters with hot gas, another selection from the same survey in largely the same clusters, give +0.001. So the mean test S is largely known beforehand; that is why RULED OUT asks for the trend test too, which nobody has read. OPD1 found no outside pull from the cosmic web in 10,728 discs.

## What I expect

Reading 2 (main form): RULED OUT 0.75, HARD PRESSED 0.1, CANNOT TELL 0.1, SEEN 0.05. Reading 3 (PLAIN): HARD PRESSED 0.55, RULED OUT 0.15, SEEN 0.15, CANNOT TELL 0.15. Reading 1: NOT SEEN TO FAIL 0.7.

## Files

`psc1.py count | forecast | known | power` (run before this page; no cluster width), `read`, `mutate`, `grade` (after it). Outputs: `count.out`, `forecast.out`, `forecast.json`, `known.out`, `power.out`; later `read.out`, `read.json`, `mutate.out`, `grade.out`, `discs_<footing>.csv`.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
