# XCS1, blind second program: CANNOT TELL

Information only; adopts nothing; changes no gate word. Written from FROZEN_CRITERIA.md and the three tables alone.

**Answer.** At equal starlight, X-ray light goes as central speed to the power c = 0.7 +- 2.1 (95 per cent: -3.3 to 5.4). Word: **CANNOT TELL**. No stress row changes it.

**Sample.** 46 galaxies, 22 detections, 24 upper limits (43 SDSS speeds, 3 MaNGA). This needs H0 = 70 in the redshift distance, which the criteria do not state. H0 = 75 adds NGC 4425 and NGC 4476, both limits: 48 galaxies, c = 0.9 +- 2.1, same word. H0 = 70 was chosen before the real slope was read, because it returns the 46 of the criteria.

**Method.** Bayesian fit by Gibbs chain: each upper limit is filled in with random values below it, flat priors on a, b, c and the scatter. c is the median; the error is half the 16 to 84 per cent range. Fit: b = 2.2 +- 0.7, scatter 0.84 +- 0.15 dex. A direct likelihood curve, run afterwards, peaks at c = 0.3 (1 sigma -1.4 to 2.2; 95 per cent -3.1 to 4.4).

**Planted tests, before the real slope** (400 each, scatter 0.5, each galaxy with its own observing limit):

| planted c | mean back | 1 sigma covers | CLIMBS AS NEEDED | CANNOT TELL | DOES NOT CLIMB |
|---|---|---|---|---|---|
| 0 | 0.26 | 66 % | 1.5 % | 22 % | 76 % |
| 3.8 | 4.16 | 69 % | 65 % | 31 % | 3.5 % |
| 6.6 | 7.22 | 68 % | 97 % | 3 % | 0 % |

Coverage is inside 55 to 80 per cent, so the errors were not corrected. The mean at 6.6 is 0.62 too high, a little over the 0.5 allowed. If instead the very same 24 galaxies are kept as limits, coverage still passes (62 to 64 per cent), but c comes back 1.1 to 1.2 too high: the fit then leans toward a climb. The whole table without speed gives b = 2.07 +- 0.09 (KA2 passes). KA3, the shuffle test, was not run.

**The test is weaker than those tests say** (run after the real slope was read). The real scatter is 0.84 dex, not 0.5. At 0.84 a planted 6.6 reads CLIMBS AS NEEDED in 66 per cent, under the 70 per cent line, so the test is WEAK by the criteria's own rule; a planted 3.8 does so in 41 per cent.

**Stress rows** (all CANNOT TELL)

| row | galaxies | c |
|---|---|---|
| detections only | 22 | -0.7 +- 2.7 |
| stars off, limit set at a tenth of the total | 46 | 0.6 +- 2.7 |
| stars off, limit set at the total | 46 | 1.2 +- 2.5 |
| log distance term | 46 | -0.2 +- 2.0 |
| log L_X above 42.5 out | 42 | 2.6 +- 2.2 |
| type -3 and earlier | 30 | 3.3 +- 2.7 |
| log L_B above 10.0 | 34 | 0.3 +- 2.5 |
| SDSS speeds only | 43 | 1.0 +- 2.0 |
| without IC 310 (moves c most) | 45 | 1.9 +- 2.3 |
| without NGC 4233 (second) | 45 | 1.8 +- 2.2 |
| without NGC 5173 (third) | 45 | 0.2 +- 2.2 |

## Extra, not in the criteria
Speed and starlight are almost one quantity here: correlation 0.93, which makes the error on c 2.7 times larger. The fit can trade one for the other (correlation of b and c: -0.86). With the starlight steepness held fixed, the word follows the value chosen: b = 1.0 gives c = 4.1 +- 1.2 and b = 1.5 gives 2.6 +- 1.1, both CLIMBS AS NEEDED; b = 2.0 gives 1.3 +- 1.0 and b = 2.5 gives 0.0 +- 1.0, both DOES NOT CLIMB. Ignoring starlight gives 7.3 +- 1.4. So a steep climb with speed alone says nothing about a climb at equal starlight.

## Remarks on the criteria
- "CLIMBS AS NEEDED" only needs c + 2 sigma above 3.8, not c itself: c = 2.6 +- 1.1 earns it. "Climbs, and the needed amount is not excluded" would be truer.
- The planted scatter of 0.5 dex is too small for these galaxies, so the power test is too kind.
- H0, the pattern of limits in the planted tests, and the new limit when stars are taken off are not specified.
- 3.8 is a line for the total gas; X-ray light also depends on temperature and on how concentrated the gas is.

Files: `blind_xcs1.py` with `sample`, `planted`, `real`, `after`; outputs in the matching `.out` files.

---

# Amendment A1, the larger sample: DOES NOT CLIMB, FRAGILE

Written from AMENDMENT_A1.md, the frozen criteria and the tables. The amendment quotes the lane's c for the 46 and its counts for the 140, so the counts here are not blind.

**Answer.** c = 1.35 +- 0.98 (95 per cent: -0.6 to 3.4). Two errors down is -0.6, two errors up is 3.3, below the line at 3.8. Word: **DOES NOT CLIMB**, and it is **FRAGILE**: 7 of 13 rows change it.

**The word and the numbers part ways.** The numbers do not show that there is no climb. The probability that c is above 0 is 92 per cent. What they disfavour, on the full sample, is a climb as steep as 3.8 (probability 1 per cent). The fair sentence is: "a climb is likely but not shown, and on the full sample it is smaller than the line asks for." The second half is fragile too: several rows leave 3.8 open.

**Sample.** 140 galaxies, 66 detected, 74 limits; 103 ATLAS3D speeds; 35 in Virgo. New against the 46: 94, of them 44 detected and 50 limits.

**Planted tests, before the real slope** (400 each, scatter 0.75, own observing limits)

| planted c | mean back | 1 sigma covers | CLIMBS AS NEEDED | TOO LITTLE | DOES NOT CLIMB | CANNOT TELL |
|---|---|---|---|---|---|---|
| 0 | -0.01 | 66 % | 1.5 % | 1 % | 97.5 % | 0 % |
| 3.8 | 3.85 | 69 % | 93 % | 0 % | 3 % | 4 % |
| 6.6 | 6.61 | 67 % | 99.8 % | 0 % | 0 % | 0.2 % |

No correction of the errors was needed, and the test is not WEAK. With the speed beyond its trend with starlight shuffled, the mean c is 0.12 +- 0.10. The real scatter came out as 0.81 +- 0.07, close to the 0.75 planted.

**Rows**

| row | galaxies | c | word |
|---|---|---|---|
| new galaxies alone | 94 | 1.1 +- 1.0 | same |
| Virgo left out | 105 | 2.0 +- 1.2 | CANNOT TELL |
| ATLAS3D speeds only | 103 | 0.9 +- 1.0 | same |
| near infrared starlight, ATLAS3D distances | 103 | 0.6 +- 1.1 | same |
| detections only | 66 | 1.1 +- 1.2 | same |
| stars off, limit at a tenth of the total | 140 | 2.6 +- 1.5 | CANNOT TELL |
| stars off, limit at the total | 140 | 2.1 +- 1.2 | CANNOT TELL |
| log distance term | 140 | 0.9 +- 0.9 | same |
| log L_X above 42.5 out | 135 | 1.75 +- 0.90 | same, by a hair |
| type -3 and earlier | 78 | 2.1 +- 1.3 | CANNOT TELL |
| log L_B above 10 | 83 | 3.5 +- 1.3 | CLIMBS AS NEEDED |
| SDSS speeds only, 34 that A1 uses (43 with SDSS values: 1.0 +- 1.9) | 34 | 2.2 +- 2.2 | CANNOT TELL |
| without NGC 5273 (moves c most) | 139 | 1.9 +- 1.0 | CANNOT TELL |

Two of these rows matter most. Taking the stars off is the row closest to the gas itself; it leaves 3.8 open. The brighter galaxies alone climb at 3.5 +- 1.3, near the line; it is one row of thirteen and was not singled out beforehand.

## Extra, not in the amendment
- Probability that c is above 0: 0.92; above 3.8: 0.01; above 6.6: below 0.0001. For the full sample and this model only.
- A direct likelihood curve gives 1.3 (95 per cent -0.5 to 3.2), the same answer.
- c still hangs on the starlight steepness b (fitted 1.83 +- 0.36). Held at 1.0: c = 3.4 +- 0.5, CLIMBS AS NEEDED. At 1.5: 2.2 +- 0.5, CLIMBS TOO LITTLE. At 2.0: 1.0 +- 0.5, at 2.5: -0.1 +- 0.5 and at 3.0: -1.2 +- 0.6, all DOES NOT CLIMB. Starlight ignored: 6.0 +- 0.6.
- The three that move c most, each left out alone: NGC 5273 (c becomes 1.9), NGC 3998 (0.95), NGC 4494 (1.0). Without all three: 1.1 +- 1.1.
- NGC 5273 and NGC 3998 are, from memory and not checked here, galaxies with an active nucleus, whose X-rays need not come from hot gas. The amendment has no row for that.

Files: `blind_wide.py` with `sample`, `planted`, `real`, `extra`; outputs `wide_*.out`. `blind_xcs1.py` got only a guard so that it can be imported.
