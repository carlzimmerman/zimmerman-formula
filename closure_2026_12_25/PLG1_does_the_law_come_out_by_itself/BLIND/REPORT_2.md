# PLG1, second program: three follow-up readings

Program `b_plg1_follow.py` (uses `b_plg1.py`), numbers in `.out` and `.json`. Information only; adopts nothing; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled. **Not as blind as the first report:** addendum A1 tells the first program's error (0.215, of which light 0.146) and what its writer expected of d. No other number of it was seen.

## 1. Three times the light: IN PART, FRAGILE
Check: the old set gives 7.92e-11, +0.022 dex from the first report. Passed.

| | both | new alone |
|---|---|---|
| word | **IN PART** | **IN PART** |
| line at 10.4; slope | 11.782 +- 0.035; 0.66 +- 0.10 | 11.842 +- 0.042; 0.81 +- 0.12 |
| a0 light (bare, squeezed) | 8.61e-11 (7.02, 10.57) | 8.04e-11 (6.47, 10.00) |
| L1 d | +0.148 +- 0.161, pass | +0.118 +- 0.169, pass |
| L2 climb, light less spin | +0.278 + 0.089 = +0.367 +- 0.163 (2.25 errors), neither | +0.437 + 0.089 = +0.526 +- 0.176 (2.99 errors), neither, a hair from fail |
| L3 gas slope | -0.089 +- 0.018 (0.026 with GSH1's), pass | -0.106 +- 0.021 (0.028), pass |
| L4 ratios | 0.366, 1.059, pass | 0.350, 1.017, pass |
| kappa canonical, alt | 0.46, 0.38 (+- 0.16 dex) | 0.43, 0.36 (+- 0.17 dex) |

Rows on both. IN PART: DECADE, 65 to 300, squeezed, radio, lighter stars, concentration up, concentration down. THE LAW COMES OUT BY ITSELF: KiDS (L2 1.6 errors), 45 to 205 (1.5), bare (1.99), no line (1.96). CANNOT TELL: DESI discs (error of L1 0.218).

Every change to COMES OUT is L2 slipping just under or well under 2 errors; none is a change of L1, L3 or L4.

## 2. SPARC's whole curves, nothing adjusted (60 galaxies, 1,609 points)
Miss in dex of pull; mean = measured less forecast; last column: miss (all points) less the law's with a0 refitted to each of 300 draws.

| | points | galaxies alike | last point | mean | own a0 | less refitted law |
|---|---|---|---|---|---|---|
| UniverseMachine | 0.126 | 0.120 | 0.127 | +0.058 | 7.11e-11 | +0.016 +- 0.006 |
| Simba | 0.128 | 0.121 | 0.131 | +0.057 | 7.11e-11 | +0.018 +- 0.006 |
| TNG100 | 0.114 | 0.125 | 0.113 | -0.031 | 1.43e-10 | +0.004 +- 0.005 |
| **TNG300** | **0.109** | 0.117 | 0.109 | -0.020 | 1.32e-10 | **-0.001 +- 0.005** |
| light, first line | 0.125 | 0.124 | 0.144 | +0.032 | 8.02e-11 | +0.015 +- 0.004 |
| light, three times | 0.118 | 0.118 | 0.124 | +0.016 | 9.38e-11 | +0.008 +- 0.003 |
| law, a0 fitted (1.16e-10) | 0.111 | 0.115 | 0.110 | 0.000 | | |
| law, canonical | 0.115 | 0.114 | 0.108 | +0.027 | | +0.005 +- 0.003 |
| law, alt | 0.111 | 0.114 | 0.109 | +0.003 | | +0.001 +- 0.001 |

Halos of TNG, with nothing fitted, do as well as the law with a0 fitted. UniverseMachine and Simba do worse by 2.7 and 3.0 errors with all points alike, by 1.2 and 1.5 with galaxies alike. No row beats the law by more than its scatter.

## 3. Does a0 climb with mass?
**Discs** (slope of log a0 per dex of ordinary mass; +- from discs drawn again):

| | slope | radio alone | DESI alone | stars +0.1 | stars -0.1 | `lmd` for `lms` |
|---|---|---|---|---|---|---|
| **measured** | **-0.089 +- 0.049** | -0.024 | -0.156 | -0.211 | -0.016 | -0.528 |
| light, first line | +0.264 | +0.375 | +0.152 | +0.262 | +0.270 | +0.062 |
| light, three times | +0.278 | +0.395 | +0.157 | +0.275 | +0.286 | +0.067 |
| UniverseMachine | +0.372 | +0.536 | +0.184 | +0.362 | +0.384 | +0.084 |
| Simba | +0.479 | +0.666 | +0.270 | +0.463 | +0.500 | +0.161 |
| TNG100 | +0.471 | +0.746 | +0.181 | +0.458 | +0.486 | +0.135 |
| TNG300 | +0.552 | +0.804 | +0.289 | +0.536 | +0.576 | +0.200 |

Measured is flatter than every forecast in every column. Measured less forecast: UniverseMachine -0.46, Simba -0.57, TNG100 -0.56, TNG300 -0.64, each +- 0.05 from the draws alone. With star scale and radio/DESI added (halves of the differences in the table, in squares) that is 3.1, 3.5, 2.4 and 3.0 errors.

**Own test.** True log star mass = `lms` + t (`lms` - 10.4). t that brings the measured slope to the forecast's:

| | forecast held | forecast given the same stars |
|---|---|---|
| light first line, three times | -0.18, -0.18 | -0.26, -0.28 |
| UniverseMachine | -0.22 | -0.40 |
| Simba, TNG100, TNG300 | -0.27, -0.26, -0.30 | none within +- 0.5 |

t = -0.25 means stars 0.15 dex too heavy at 11.0 and 0.15 dex too light at 9.8. Going from `lms` to DESI's own masses moves the slope the other way.

**SPARC, three groups of 20** (middle log ordinary mass 10.50, 10.81, 11.16):

| | slope | a0, 1e-11 |
|---|---|---|
| **measured** | **+0.23 +- 0.15** (stars +0.1: +0.19; -0.1: +0.28) | 9.6, 11.9, 13.6 |
| UniverseMachine | +0.11 +- 0.03 | 6.7, 6.7, 7.9 |
| Simba | +0.13 +- 0.04 | 6.6, 6.6, 8.0 |
| TNG100 | +0.10 +- 0.04 | 12.9, 14.9, 15.1 |
| TNG300 | +0.19 +- 0.04 | 11.4, 13.1, 15.1 |
| light, first line; three times | 0.00 +- 0.05; +0.02 +- 0.04 | 7.9, 8.5, 7.9; 9.0, 9.7, 9.4 |

SPARC agrees with all of them, and also with no climb (1.6 errors). It cannot decide.

## Decided before looking
Simulated halos on SPARC get no added squeezing (as part B); light is the middle of bare and squeezed. Best a0 on SPARC by least squares in log pull. The refitted law is fitted to all points alike also where the miss counts galaxies alike. Draws: whole galaxies (300), discs within class and kind (200), galaxies within group (300). Tilt pivot 10.4, range +- 0.5.

## What I think is wrong, either way
1. **Against the law:** TNG's tie is made with no free number; the law's miss used one fitted on the same points. TNG's halos are not tuned to these curves.
2. **For the law:** of four universes the best is being picked after the fact; two are worse. The flat measured a0 of the discs is what a law asks for, and no universe gives it.
3. **The two samples do not agree on a0:** SPARC reads 1.16e-10, the discs 6.1e-11. So UniverseMachine and Simba are right on the discs and low on SPARC, TNG right on SPARC and high on the discs. No universe is right on both, and neither is one a0. Until that is understood, "which universe is right" depends on the sample.
4. **The climb is not a clean win for the law.** It rests on one star-mass scale: DESI's masses give -0.53, which no constant a0 allows either. The simulated climbs also assume `lmd` is exact; scatter in it would mix lighter galaxies into the top class and flatten them. Not tested here.
5. **L2's word turns on tenths of an error:** 2.25 on both, 1.96 and 1.99 in two rows, 2.99 on new alone. Quote the number, not the word.
6. Most of L1's error is now squeeze and star mass (0.089 each), not light (0.061). More light will not help further.
