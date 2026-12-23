# GSP2, blind second program: age takes a part, but the plan's guard makes it CANNOT TELL

2026-12-23. From FROZEN_CRITERIA.md, ADDENDUM_A1.md and the data alone. The lane's programs, results, departures and commits were not opened. Known: GSH1 and GSP1.
**Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Not theory closed.

## Words

| footing | FASHI, first word | ALFALFA, first word | **lane word by my plan** | without the guard | second word (both, and lane) |
|---|---|---|---|---|---|
| canonical | AGE TAKES A PART, barred by control 2 | AGE TAKES A PART | **CANNOT TELL** | AGE TAKES A PART, FRAGILE (r1) | **STAR MASSES COULD DO IT**, no row changes it |
| alt | the same | the same | **CANNOT TELL** | AGE TAKES A PART, FRAGILE (r1) | **STAR MASSES COULD DO IT**, no row changes it |

**Why two lane words.** Control 2 failed for FASHI (30 of 40 where 34 are asked). My plan, written before any real speed was read, says a failed control 2 bars every first word. The rule says "the word it guards may not be given" and does not name the word. What failed is that DOES NOT CARRY IT came too seldom. PASSENGER and A PART came in none of the 40. If control 2 bars only DOES NOT CARRY IT, the lane word is AGE TAKES A PART on both footings. That reading was not in my plan, so I do not claim it.

## The frozen run (false trends off; errors are full errors, A without the age entry as the addendum says)

| sample, footing | discs | B0 | B1 | B2 | A | A2 | T (2.5 to 97.5) |
|---|---|---|---|---|---|---|---|
| FASHI canonical | 4,628 | -0.063 +- 0.021 | -0.053 +- 0.021 | -0.030 +- 0.024 | +0.138 +- 0.010 | +0.142 +- 0.169 | 0.43 (0.34 to 0.52) |
| ALFALFA canonical | 1,921 | -0.083 +- 0.021 | -0.076 +- 0.021 | -0.056 +- 0.027 | +0.101 +- 0.010 | +0.084 +- 0.153 | 0.27 (0.20 to 0.35) |
| FASHI alt | 4,628 | -0.064 +- 0.021 | -0.054 +- 0.021 | -0.031 +- 0.024 | +0.141 +- 0.010 | +0.146 +- 0.166 | 0.43 (0.35 to 0.52) |
| ALFALFA alt | 1,921 | -0.085 +- 0.021 | -0.078 +- 0.021 | -0.057 +- 0.026 | +0.102 +- 0.010 | +0.090 +- 0.151 | 0.26 (0.20 to 0.34) |

- Chance errors, canonical (B0, B1, B2, A, A2): FASHI 0.0044, 0.0044, 0.0044, 0.0096, 0.0102; ALFALFA 0.0051, 0.0051, 0.0050, 0.0095, 0.0102.
- With 0.05 in place of 0.10 for old stars at one colour, A2 is 1.7 (FASHI) and 1.1 (ALFALFA) errors from zero; without that entry 13.1 and 8.0 (canonical).
- **Colour takes nothing from age** (A2 is about A). Beside age, colour's own slope is -0.017 (FASHI) and +0.037 (ALFALFA).
- False trends taken off A: +0.055 and +0.046. Taken off B0, B1, B2: at most +0.014.

## Controls (40 made-up samples each)

| control | FASHI | ALFALFA |
|---|---|---|
| 1 law true | PASS | PASS |
| 2 gas share drives: DOES NOT CARRY IT in at least 34 | **FAIL, 30** (PASSENGER in 0) | PASS, 36 (PASSENGER in 0) |
| 3 age drives | PASS, PASSENGER in 40 | PASS, PASSENGER in 40 |
| 4 red stars heavier: never BEYOND | PASS | PASS |
| 5 ages shuffled | PASS, 40 of 40 | PASS, 38 of 40 |
| 6 age effect 0.27 (no mark) | PASSENGER 40; second word STAR MASSES 40 | PASSENGER 40; STAR MASSES 39, UNDECIDED 1 |

- **This is the third round, and all three ran before any real speed was read.** Round 1 passed controls 1 to 4 (control 2 with 35 and 38) and failed 5, because shuffled ages were given the false trend of the real ones. Round 2 gave each made-up sample its own false trends: 5 passed, 2 failed in both (21 and 32), and A came back 0.006 to 0.008 too high with the law true. That was a fault of mine (masses blurred twice), repaired for round 3, which PLAN.md declared final. Outputs are kept in controls_v1 and controls_v2.
- Real speeds with shuffled ages (`run.py mutate`, exits 1): before false trends A is +0.003 to +0.010, within 3 chance errors in 79 of 80 shuffles. After them it is -0.020 to -0.029, because the shuffle ties ages to listed masses and the false trend expects true ones.

## Rows

- Lane word without the guard: only **r1** (H-delta) gives another, CANNOT TELL on both footings. A stays above 3 errors, but T reaches down to 0.04 (ALFALFA) and 0.10 (FASHI alt).
- FASHI alone becomes PASSENGER OF AGE in r2 (T 1.34) and r3 (T 0.87) on both footings. ALFALFA stays A PART, so the lane word does not move.
- With 0.8 more colour slope (r5) A is still +0.125 and +0.082. A is larger in light discs (r8: +0.315, ALFALFA +0.253 but only 554 discs) than in heavy ones (r7: +0.112, +0.080). ALFALFA has no vote in r8 and r9.

## Measured rotation curves

94 of the 164 discs have a usable spectrum. A = **+0.167 +- 0.069** canonical, +0.180 +- 0.059 alt; 0.4 to 1.3 joint errors from the samples. Not CONTESTED.

## Printed, no word

- With halos in place of the law A is still there: +0.104 to +0.129 (FASHI), +0.052 to +0.087 (ALFALFA) for counted, Moster, lensing and Simba halos. So the age trend favours neither side.
- DESI against SDSS Dn4000: 54 FASHI discs, DESI higher by 0.087, spread 0.080 (listed errors 0.056), correlation 0.92; 37 ALFALFA discs, 0.031, 0.065, 0.94. SDSS against itself: 0.052, listed 0.037, so the listed errors are too small by about 1.4.

## Attacks, AFTER THE FACT (they change no word)

1. **Random star-mass errors larger than 0.12 dex. The weakest point.** At 0.16, A falls to +0.096 and +0.070 and T to 0.24 and 0.16; the words hold, ALFALFA just (T from 0.10). At 0.20, A is +0.053 and +0.025 and both words become CANNOT TELL. The frozen 0.08 to 0.16 entry misses this, since it moves the forecast but not the false trend. With it, A's error is about 0.03, not 0.010: still about 4.2 and 3.3 errors from zero.
2. **An old middle widens the line.** W20 in place of W50 (FASHI): A falls from +0.138 to +0.092, A2 from +0.142 to +0.080. So about a third may be line shape. How peaked the light is, Sersic index, tilt, distance and a bent mass trend leave A at +0.128 to +0.167 (FASHI) and +0.099 to +0.114 (ALFALFA). The measured curves, free of this, agree with A but are rough.
3. **Old stars heavier at one colour.** To remove A2, star masses must rise by 0.68 (FASHI) or 0.42 (ALFALFA) dex per unit of Dn4000 at one colour. DESI's FastSpecFit models give -0.14 to -0.31 per r light for 1,251 to 2,167 galaxies below redshift 0.09: the other way. This is model-made. Star masses from 3.4 micron light (scaled to the same middle) give A +0.168, A2 +0.181. So the second word means "not excluded", as the addendum says, and these point against it.
4. **Dust in the colour.** If stars are heavier with dust-free colour by 1.5 dex per mag, the law true, A2 comes out at up to +0.061 (FASHI) and +0.053 (ALFALFA), against +0.142 and +0.084 measured. Part of A2 could be this.

## Unclear or, I think, mistaken in the rules

- **T has no calibration error.** Section 4 says a wrong zero largely drops out. It does from B1 less B2 (-0.022, -0.020), not from T, which divides by B1. One calibration error moves T from about -0.02 to 0.79 (FASHI) and -0.07 to 0.55 (ALFALFA). PASSENGER against A PART hangs on that zero, as r2 and r3 show.
- **The first word does not mean history.** With the law true and red stars heavier (control 4) it says AGE TAKES A PART in 39 of 40.
- **"The word it guards"** (section 8) is not defined for control 2. DOES NOT CARRY IT is hard to earn: A's error is about 0.009, and gas-share noise alone leaks +0.007 to +0.012 into A.
- **r1 is a poor clock.** The listed H-delta has noise in 0.34 (FASHI) and 0.24 (ALFALFA) of its squared spread, Dn4000 0.03 and 0.02. To my knowledge this column is also not cleaned of emission, which hides young stars. FRAGILE rests on this row alone.
- 61 FASHI discs share a fibre with another source; without them nothing moves by more than 0.005.

## Files

`common.py` (match, fit, errors, words), `check_fit.py`, `controls.py`, `run.py` (base, rows, join, mutate), `curves.py`, `extras.py`, `attack.py`, one `.out` for each run, `table.npz` (matched columns). Order: common, check_fit, controls, run base, rows, join, curves.
