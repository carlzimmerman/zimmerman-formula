# WBM12, second program: parts A and B

2026-12-24. Written from FROZEN_CRITERIA.md alone; no other file of the lane was opened. Information only: adopts nothing, moves no gate word. No new evidence for or against a boost.

**Order.** Steps 0 to 4 (light, planted tests) ran before any real mass was set against light and any real speed was read. The main ways of reading (orbits: likelihood weights with a scatter of their own; pairs: middle) were fixed then. Steps 6, 7, 9, 10, 11 were written after part A was seen; they have no vote.

## Planted tests

Error = scatter of one try.

| planted slope | orbits, 114 systems | pairs, middle | pairs, shape |
|---|---|---|---|
| 0 | 0.01 +- 0.24 | -0.03 +- 0.17 | 0.02 +- 0.13 |
| 0.7 | 0.68 +- 0.25 | 0.68 +- 0.17 | 0.73 +- 0.13 |
| 1.5 | 1.42 +- 0.25 | 1.51 +- 0.17 | 1.55 +- 0.13 |

The orbits carry errors of light here. They were planted with a scatter of 0.10 in mass; the real scatter is 0.19, so the real error is twice the planned one.

Part B, slopes in the order of the table below:

- BMS1's steps planted as true: -0.075, -0.031, -0.101, -0.151, -0.149 before; within 0.025 of 0 after the correction.
- Formula masses planted as true, then "corrected" by mistake: +0.083, -0.013, +0.072, +0.070, +0.080.

## A: NOT MASS ALONE, FRAGILE

b_orbit 0.42 +- 0.49 (114 systems), b_pairs 1.79 +- 0.20 (15,215 pairs; by shape 1.91 +- 0.14): 2.6 joint errors apart, the line is 2.5.

| row | b_orbit | b_pairs | word |
|---|---|---|---|
| both beyond M_G 5 | 0.49 +- 0.46 | 1.89 +- 0.24 | NOT MASS ALONE |
| excess below 0.2 | 0.42 +- 0.49 | 0.91 +- 0.26 | CANNOT TELL |
| stated error below 0.15 | 0.06 +- 0.51 | main | NOT MASS ALONE |
| RUWE below 1.05 | main | 1.34 +- 0.24 | CANNOT TELL |
| old lists | main | 1.58 +- 0.24 | CANNOT TELL |
| new lists | main | 2.24 +- 0.33 | NOT MASS ALONE |
| one star brighter (no vote) | -0.08 +- 0.27 | main | NOT MASS ALONE |

The orbits read by their middle give 0.87 +- 0.39, by the plain mean 0.66 +- 0.51: both CANNOT TELL.

## B: IN PART by the letter, FRAGILE

No colour term, since b_orbit is 0.9 errors above 0. Same pairs before and after.

| | old wide near | old wide far | old close | new wide | new close | chi2 |
|---|---|---|---|---|---|---|
| before | -0.069 +- 0.040 | -0.141 +- 0.044 | -0.033 +- 0.020 | -0.036 +- 0.029 | -0.043 +- 0.018 | 23.7 |
| after | +0.016 +- 0.050 | -0.105 +- 0.047 | +0.062 +- 0.023 | +0.095 +- 0.034 | +0.075 +- 0.025 | 18.5 |

- The errors shown are the pairs' own; the steps' spread (0.013 to 0.019) comes on top in chi2 after. Added without its links between the lists, chi2 after is 22.4.
- With a colour term of 0.42: chi2 47.4, THE MASSES DO NOT FIT THE PAIRS. So the word of B hangs on the 2-error line of A, and the orbits read by their middle (2.2 errors) would switch the term on.
- By shape: 42.3 before, 21.3 after, IN PART.
- Made-up Newton pairs without hidden stars have slopes within 0.02 of 0, in all five lists.
- Four of five slopes turn positive. They look like the planted case "formula masses were right, corrected by mistake", except old wide far, which stays low.

## What is behind it (no vote)

- **The pairs' answer is not a straight line.** From excess -0.3 to +0.05 nothing moves; at 0.10 to 0.15 the pairs ask for +0.39 in ln mass, at 0.2 to 0.3 for +0.73. Only 2 of the 114 orbit systems are redder than 0.10. The two slopes are read over different ranges of redness.
- **Hidden stars can do this.** An unseen star with 0.2 to 1 of the light makes a star look 0.14 to 0.28 mag too red and hides 0.49 to 0.56 in ln mass. Planted with redness NOT mass, a rough model with hidden twins in 30 per cent of the stars redder than 0.10 gives b_pairs 1.0; with 60 per cent, 2.3. Orbit systems have the light of their two stars taken apart and are free of this.
- **Between M_G 4.5 and 8.5 the pairs ask for no trend with brightness:** 0.003 +- 0.018 per mag. BMS1's steps are 0.048 per mag there.

## The measured masses

- First and second stars agree at equal brightness (0.005 +- 0.019). Stated errors of light ratio and mass do not make the steps (0.010 at most).
- **Eclipsing masses are higher than astrometric ones** at equal brightness, by 0.079 +- 0.022 (middle) or 0.070 +- 0.040 (mean); 59 against 181 systems, first star brighter than M_G 4.5. Eclipsing systems have no light ratio, so none of them is in BMS1's steps. A real difference between close and wider doubles is possible.
- **Stated mass errors are too small:** the leftovers run from -4.6 to +6.0 stated errors (5 to 95 per cent).
- **The step at M_G 8 to 9 is 14 stars,** worth 8 by weight; plain mean 0.100 +- 0.037, against BMS1's 0.090 +- 0.024.
- The light ratios of the ORBITAL_SB2 systems probably come out of the same orbits as the masses. Not checked in Gaia's papers.

## Rules that were unclear

- "Cut at 0.3": held at 0.3 here, not thrown out.
- Which weights for the orbits, and which brightness. The weights change the word; the brightness hardly matters.
- Whether strong pairs are chosen anew with the new masses (chi2 18.1 if so, same word).
- Whether the steps' spread is added with its links between the lists.
- IN PART also covers slopes that turned over.

Not done: the row on the level of the speeds, part C, part K.
