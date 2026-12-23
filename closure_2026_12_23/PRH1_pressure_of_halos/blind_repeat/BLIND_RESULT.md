# PRH1, blind second program: result (2026-12-23)

Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. No footing enters.
Written from `FROZEN_CRITERIA.md` and `AMENDMENT_A1.md`, before the first program's sky numbers were known to the writer.
Files: `blind_core.py` (machinery), `blind_read.py box` -> `blind_box.out`, `blind_read.py sky` -> `blind_sky.out` (read once), `blind_after.py` -> `blind_after.out` (looks after the reading, no vote).

## Result

**Word by the frozen rule: CANNOT TELL.** Joint ln S' = +0.438 +- 0.068 (chance) +- 0.080 (common); S' = 1.55; w = +0.81, E = 0.54, so w is 1.5 E.

**The word hides a large offset.** ln S' itself is 4.2 total errors from zero (0.438 against 0.105). The formula for w runs away as S' nears 2, so E is 0.54 at the measured S' but would be 0.07 at S' = 1. The page does not say where E is taken; this program was written, before the reading, to take it at the measured S'. With E taken at S' = 1 the word would be PRESSURE SEEN, since both skies have the same sign. This is a gap in the rule, and it decides the word.

| log star mass | S0 UniverseMachine | S0 TNG300 | S0 | S sky | S' |
|---|---|---|---|---|---|
| 10.6 to 10.9 | 1.246 +- 0.065 | 1.160 +- 0.069 | 1.202 | 4.34 +- 3.89 | 3.61 |
| 10.9 to 11.2 | 1.204 +- 0.068 | 1.150 +- 0.044 | 1.177 | 2.08 +- 0.37 | 1.77 |
| 11.2 to 11.5 | 1.242 +- 0.048 | 1.144 +- 0.043 | 1.192 | 1.92 +- 0.15 | 1.61 |
| 11.5 to 11.8 | 1.266 +- 0.101 | 1.182 +- 0.077 | 1.223 | 1.47 +- 0.22 | 1.21 |
| 11.8 to 12.6 | 1.127 +- 0.266 | 1.362 +- 0.182 | 1.239 | 1.74 +- 1.07 | 1.41 |

Errors of ln S' by class 0.90, 0.18, 0.08, 0.16, 0.63; weights 0.01, 0.14, 0.66, 0.18, 0.01. One class carries two thirds of the answer.

- **KiDS alone:** ln S' = +0.301 +- 0.080 +- 0.085, S' 1.35, w +0.36, E 0.25: CANNOT TELL.
- **DECADE alone:** ln S' = +0.480 +- 0.098 +- 0.081, S' 1.62, w +1.07, E 0.92: CANNOT TELL.
- **Planted 0.7:** comes back as 0.67, 0.69, 0.70, 0.70, 0.69 (UniverseMachine) and 0.68, 0.69, 0.70, 0.70, 0.69 (TNG300); with sky-sized noise on the light 0.67 to 0.70.
- **Slope on log halo mass:** -0.34 +- 0.20 per decade, NO TREND.
- **Eleven variants:** all CANNOT TELL; ln S' runs from +0.34 (speeds inside 0.7 RC) to +0.51 (redshift below 0.15). The word is not FRAGILE.

## Checks

1. Cross signal: chi-square 26.8 of 40, p 0.95. Pass.
2. Random points: 0.19 of the light's error (line 0.33). Pass.
3. Light fits: p 0.79, 0.24, 0.04, 0.06, 0.33. Pass.
4. KiDS less DECADE: -0.18, 1.5 errors (line 2.5). Pass.
5. Planted 0.7: pass.
6. Companions per host, sky over box: 0.64, 0.56, 0.45, 0.36, 0.23 (UniverseMachine), 0.67, 0.50, 0.36, 0.24, 0.14 (TNG300). Far beyond the factor 1.5 to be named; the sky's hosts are not like the boxes' hosts at equal star mass.

## Where the offset comes from (looked at after the reading)

- **The light is low; the speeds are ordinary.** In the three classes that carry the weight (10.9 to 11.8), the sky's light is 0.57 to 0.59 of UniverseMachine's and 0.51 to 0.68 of TNG300's, while the mean-square speeds are 0.77 to 1.03 and 0.76 to 1.26 of theirs.
- **False centres push S up.** In the boxes, true centres alone give S 1.02 to 1.20 (UniverseMachine) and 1.07 to 1.23 (TNG300). Satellites taken for hosts give 2.6 or more. They hold 0 to 13 and 2 to 11 per cent of the weight. The sky may hold more, because a heavier neighbour without a measured redshift goes unseen. A straight-line estimate says about 0.6 of the weight would be needed in class 11.2 to 11.5, so this alone looks too small, but it was not tested.
- **The spread's definition matters.** Using the middle of the speed mixture in place of its mean square gives S' 1.68, 1.31, 1.18, 1.20 in the upper four classes. In class 11.2 to 11.5 that is 1.31 against 1.61.
- Leaving out the fibre correction of the companions' profile moves S' by 0.06 or less.

So the offset is not evidence of pressure by itself: a zero point from hosts with 1.5 to 7 times more companions and up to twice the light is a weak one for these hosts. Part of the gap in companions may be the catalogue's brightness limit; not tested.

## Choices made here that the page leaves open

All were made before the sky was read.

- Only companions more than 0.1 dex lighter than the host are used, at all speeds. The host rule removes heavier ones only inside 2,000 km/s and would leave a step in the floor.
- "Spread" is the mean-square speed of the mixture; its width is free in each class.
- The box part of the common error is the weighted mean of the absolute half differences, 0.038 (0.036 with signs). The option term is 0.05 as allowed; the boxes were not rebuilt.
- Host weights inside 1,500 km/s, chance ones from 2,500 to 4,000 km/s.

## Blindness

No forbidden file, log or memory note was opened. Two things were seen: the first program's S0 values, which are printed in the frozen page, and one commit title about PRH1 that was shown unasked at the start (planted 0.7 read as 0.69 to 0.71; companions 14 to 44 per cent too heavy where nothing is wrong). Neither holds a sky number. Names of the first program's new files, one of them `RESULT.md`, appeared in a folder listing after the reading; none was opened.
