# WPD6 result: the word BAD MEASUREMENTS DOES NOT HOLD (corrected the same day). Why Gaia's binaries weigh about 4 per cent less is NOT KNOWN; the eclipsing masses stand

**Correction, 2026-12-29, found while testing the paper [WPN1](../WPN1_wide_pairs_paper/afterwards.py) (`afterwards.out` there).** By the frozen rule the word was BAD MEASUREMENTS. The rule was poor: it split the stars by their error in per cent, and a mass that comes out low by chance has a larger error in per cent, so the split itself sorts light stars into the last group.
- **Split by the absolute error instead, the trend is gone:** -0.031 +- 0.016, -0.092 +- 0.030, -0.064 +- 0.022, +0.013 +- 0.028 from the smallest quarter to the largest.
- **Made-up binaries that are all 4 per cent light, with no link to the error** and with true errors one to two times the stated, give both patterns to within two or three errors.
- **So the cause is open,** and the 1.29 of WPD3 and the 3.8 / 4.4 of WPD4 are what holds if Gaia's binaries are right. We still use the eclipsing ones: their tilt is seen, and they are the better measured.
- **The joined number had left out the 839 triples of [WBM19](../../closure_2026_12_25/WBM19_wide_companions_of_resolved_pairs/RESULT.md),** which lie at the full boost. With them: **0.16 +- 0.22 / 0.16 +- 0.19, 3.8 / 4.5 errors from the law,** 0.7 / 0.9 from Newton. With the older line read the other way ([WBM25](../../closure_2026_12_26/WBM25_do_the_two_readings_agree/RESULT.md)): 3.3 / 4.0. With Gaia's binaries as the scale: 3.5 / 4.1, and with both 3.0 / 3.6. **Quote these, and the ceiling 1.20 to 1.21 (1.29 with Gaia's binaries).**

The page as first written follows. Its words on the cause and its "4.1 / 4.8" no longer hold as the numbers to quote.

---

First heading: WPD6 result: BAD MEASUREMENTS. Gaia's well-measured binaries agree with the eclipsing ones; the light masses come from the poorly measured

2026-12-29. [Rules](FROZEN_CRITERIA.md) and [program](wpd6.py) committed first (dabf09fac3). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L\* are FITTED. Pairs of numbers are canonical / alt, never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## A. Gaia's binaries, split by how well they are measured
M_G 3.5 to 7. ln(Gaia's mass / our formula), less the eclipsing binaries' middle ([WPD5 B](../WPD5_how_heavy_are_the_stars/RESULT.md)); 0 is agreement.

| stated mass error | stars | middle |
|---|---|---|
| **up to 3 per cent** | **33** | **+0.007 +- 0.020** |
| 3 to 6 per cent | 78 | -0.014 +- 0.015 |
| 6 to 12 per cent | 138 | -0.053 +- 0.022 |
| 12 to 31 per cent | 175 | -0.093 +- 0.030 |
| all over 3 per cent | 391 | -0.053 +- 0.014 |

The worse the measurement, the lighter the star. BMS1's 7 to 14 per cent is also a mean over a wide spread with a long light tail; the middle of all 424 stars is only 4 per cent under the eclipsing ones.

## B. The joined number with the eclipsing masses

| | our formula | eclipsing binaries | Gaia's binaries (WPD4) |
|---|---|---|---|
| all three joined, share of the law's boost | 0.11 +- 0.22 / 0.12 +- 0.19 | **0.11 +- 0.22 / 0.11 +- 0.19** | 0.18 / 0.17 |
| **errors from the law** | 4.1 / 4.7 | **4.1 / 4.8** | 3.8 / 4.4 |
| errors from Newton | 0.5 / 0.7 | 0.5 / 0.6 | 0.8 / 0.9 |

Both fresh samples: FAVOURS NEWTON, FRAGILE, as before. The known answer came back.

## What changes
- **The masses are no longer the weak point.** Eclipsing binaries and Gaia's best binaries agree with each other, and both leave the answer where our formula had it. **Quote a ceiling of 1.20 to 1.21 (about 10 per cent in speed) and 4.1 / 4.8 errors from the law.** The 1.29 of WPD3 and the 3.8 / 4.4 of WPD4 rest on the poorly measured stars.
- No new vote: the same pairs.

## Limits
- The good group is 33 stars. Which step makes poor measurements come out light (blended lines, tilts, hidden third stars) was not looked for.
- **The test of tilt could not be done:** no system with eclipses has the flux ratio it needs.
- M_G 3.5 to 7 only; fainter stars rest on 22 eclipsing ones, none fainter than 8.5.
- What stays open for the wide pairs is not mass: rows with heavy hidden stars, white dwarfs only and the farther pairs of WBM32 say something weaker, which is why the word is FRAGILE. The older line was not redone. First programs only.

Files: `split.out`, `sum.out` ("ecl2" there is "ecl" once more with other draws).
