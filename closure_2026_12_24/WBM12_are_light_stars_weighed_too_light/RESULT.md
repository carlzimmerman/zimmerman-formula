# WBM12 result: too small masses alone do not make the red pairs fast; the red stars look like two stars seen as one. Our two readings still disagree

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first (d5459ddeea); departures: `DEPARTURES.md`.
**Not new evidence** for or against a boost: the pairs of WBM2 to WBM11. Form B predicts Newton for wide pairs, so Newton is no win for it.

> **Note added after WBM13, the same day.** Two sentences below are too strong. (1) "The red stars look like two stars seen as one": judged by the partner's colour this holds for about half of the stars more than 0.1 too red; in the rest the partner is red as well. (2) "Such a reading is not on the record": WBM9 had rows without stars odd in colour, and the gap stayed. [WBM13](../WBM13_without_the_double_looking_stars/RESULT.md) made the reading: without the double-looking pairs the two readings still disagree. No number or word of this lane changes.

| part | question | word |
|---|---|---|
| A | Is redness mass? | **NOT MASS ALONE**, FRAGILE |
| B | Do measured masses remove the trend with mass? | **IN PART**, FRAGILE |
| C | Do the two readings agree with measured masses? | **CANNOT TELL**, FRAGILE: the gap hardly moves |
| C | The weak pairs by the fit | **CANNOT TELL** |
| K | The light stars in infrared light | **not run:** needs a download |

**The lightest stars themselves are not weighed here.** Gaia's double stars with measured masses end at MG 9; most fainter stars of our pairs lie beyond.

## A. Redness

How much heavier (ln mass) is a star per mag of excess red, both stars at MG 4.5 to 8.5?

| | measured orbits | the pairs' speeds | word |
|---|---|---|---|
| **main** | **+0.48 +- 0.39** (114 systems) | **+1.84 +- 0.21** (15,215 pairs) | NOT MASS ALONE |
| both beyond MG 5 | +0.51 +- 0.33 | +1.94 +- 0.23 | NOT MASS ALONE |
| stated mass error below 0.15 | +0.41 +- 0.40 | +1.84 +- 0.21 | NOT MASS ALONE |
| new lists | the same 114 | +2.24 +- 0.31 | NOT MASS ALONE |
| old lists | the same 114 | +1.58 +- 0.27 | CANNOT TELL |
| excess below 0.2 | +0.48 +- 0.39 | +0.93 +- 0.21 | CANNOT TELL |
| RUWE of the pairs below 1.05 | the same 114 | +1.39 +- 0.23 | CANNOT TELL |

Without the reddest stars the pairs ask for half as much and no longer clash with the orbits. That is the clue followed below.

## B. The trend with mass

Slope of ln speed on ln mass, strong pairs, error, distance and separation taken out. Negative: light pairs too fast.

| | before | with measured masses |
|---|---|---|
| old wide, near | -0.097 +- 0.051 | -0.026 |
| old wide, far | -0.146 +- 0.036 | -0.111 |
| old close | -0.024 +- 0.015 | +0.076 |
| new wide | -0.033 +- 0.020 | +0.097 |
| new close | -0.065 +- 0.019 | +0.054 |
| chi2 of five | 37.7 | 31.2 |

- The masses add 0.02 to 0.03 to the errors. They help the old wide pairs and overshoot in the other three groups.
- Rows: going straight on beyond MG 8.5, or adding the redness slope, makes it much worse (chi2 97 and 117: THE MASSES DO NOT FIT THE PAIRS); without the level nothing changes.
- The level: real minus what hidden stars should add was 0.030 in size, is 0.020 with measured masses. Better, not decisive.

## C. The weak pairs

| | matched minus fit, canonical / alt | the fit | matched |
|---|---|---|---|
| our masses (WBM11, comes back exactly) | 0.48 +- 0.16 / 0.41 +- 0.14 | 0.44 / 0.37 | 0.92 / 0.79 |
| **measured masses** | **0.44 +- 0.16 / 0.34 +- 0.14** | **0.46 +- 0.27 / 0.43 +- 0.24** | 0.90 / 0.77 |
| with the orbits' redness slope | 0.46 / 0.36 | 0.49 / 0.41 | 0.95 / 0.77 |
| straight on beyond MG 8.5 | 0.38 / 0.36 | 0.53 / 0.42 | 0.91 / 0.78 |
| the pairs' own slopes | 0.43 / 0.30 | 0.71 / 0.63 | 1.14 / 0.92 |
| shape only | 0.42 / 0.40 | 0.48 / 0.37 | 0.90 / 0.77 |

- By the letter CANNOT TELL, because alt stands at 2.4 errors and the line was 2.5. In plain words: **the gap stays about as it was.**
- Made-up skies with masses spoilt in this way say the same: a mass error of this size and shape moves either reading by 0.05 at most (`wbm12_C_known.out`). **Mass errors of this kind cannot make the gap,** whatever part K would say about MG 9 to 11.
- The row "the pairs' own slopes" lifts both readings and would read LEANS THE BOOST for the fit. It treats all redness as mass, which part A speaks against. Not to be quoted.

## Found afterwards, no vote: the red stars look like two stars seen as one

- **The speeds do not climb with redness, they jump** (`wbm12_level.out`). Pairs with both stars at MG 4.5 to 8.5: the same speed from 0.12 mag too blue to 0.03 too red, then +0.26 (0.13 too red) and +0.40 (0.24 too red) above that in ln speed. Metals would give a steady climb.
- Two nearly equal stars seen as one look 0.1 to 0.3 mag too red for their brightness and weigh about 1.75 times what we give them: +0.16 in ln speed if one star of the pair is such a double, +0.28 if both are (`wbm12_twin_size.out`). Equal twins do not wobble in their common light, so RUWE does not catch them. The jump is larger than the mass alone gives; the false motion of less equal doubles must add the rest, if this is right.
- **Made-up pairs with hidden stars, never tuned to a speed, show the same shape** (`wbm12_twins.out`):

| redder star too red by | old far, real / made-up | new wide, real / made-up |
|---|---|---|
| below 0 | +0.03 / +0.05 | +0.09 / +0.10 |
| 0.03 to 0.06 | +0.08 / +0.09 | +0.14 / +0.12 |
| 0.10 to 0.15 | +0.16 / +0.17 | +0.22 / +0.14 |
| 0.15 to 0.20 | +0.17 / +0.34 | +0.29 / +0.22 |
| 0.20 to 0.30 | +0.31 / +0.39 | +0.37 / +0.32 |
| beyond 0.30 | +0.09 / +0.35 | +0.37 / +0.39 |

  In the old close pairs the shape is there but weaker; in the new close pairs the real jump is larger than the made-up one. In the old lists the reddest stars of all (beyond 0.3) are not that fast; something else reddens them.
- **Without pairs that hold a star more than 0.05 too red, light pairs are no longer too fast:**

| slope on mass | all pairs | without red stars | the same with measured masses |
|---|---|---|---|
| old wide, near | -0.099 +- 0.057 | -0.110 +- 0.077 | -0.019 |
| old wide, far | -0.145 +- 0.039 | +0.035 +- 0.069 | +0.102 |
| old close | -0.025 +- 0.014 | +0.058 +- 0.026 | +0.180 |
| new wide | -0.033 +- 0.020 | +0.104 +- 0.027 | +0.258 |
| new close | -0.061 +- 0.023 | +0.045 +- 0.025 | +0.199 |

  The level falls to between a fifth and six tenths of what it was, as it should if hidden stars make it.
- **So WBM11's guess, light stars weighed too light, looks wrong.** Without the red stars the pairs would rather have light stars a little lighter, not heavier. The old near pairs do not decide.
- **The measured masses then fit the pairs badly** (last column). Either Gaia's double-lined masses lean with brightness, or the pairs do for another reason.

## The second program

Written blind from the rules by a separate agent (`second_program/`; it read only the rules, the raw columns and BMS1).

| | first program | second program |
|---|---|---|
| A, redness by orbits | +0.48 +- 0.39 | +0.42 +- 0.49 |
| A, redness by the pairs | +1.84 +- 0.21 | +1.79 +- 0.20 |
| A, word | NOT MASS ALONE, FRAGILE | the same, by a hair (2.6 joint errors, the line is 2.5) |
| B, chi2 before / after | 37.7 / 31.2 | 23.7 / 18.5 |
| B, word | IN PART, FRAGILE | the same |

- **It found the jump by itself:** nothing from -0.3 to +0.05, then +0.39 in ln mass at 0.10 to 0.15 and +0.73 beyond 0.2. It names the same cause.
- **A limit of part A that I had not seen: only 2 of the 114 measured systems are more than 0.10 too red.** The orbits test the range where the pairs show little, not the reddest stars. So part A does not show by itself that the reddest stars are not simply heavy; the jump and the made-up pairs speak for doubles.
- With another way of weighing the orbits (their middle) it gets 0.87 +- 0.39 and CANNOT TELL.
- **IN PART misleads, it says, and I agree:** four of the five slopes turn positive, as in its planted case "our masses were right and were corrected by mistake".
- **BMS1's masses have a fault of their own:** eclipsing doubles come out 0.079 +- 0.022 (ln mass) heavier than astrometric ones at equal brightness, and only astrometric ones made BMS1's steps. The stated mass errors are too small. My own look says the same (-0.02 against -0.12 at MG 3 to 4.5). So BMS1's "9 to 13 per cent too heavy" for brighter stars should not be used as a correction before this is understood.

## What follows

- **Masses are not the way out.** Measured masses move the two readings by less than 0.1 and leave the gap. Part K would tell what the lightest stars weigh, but not close the gap; I do not ask for its download now.
- **The better lead is colour as a sign of doubles.** 23 to 32 per cent of the strong pairs hold a star more than 0.1 too red. The skies of WBM11 give hidden stars to pairs without looking at their colour; the real ones sit in the red pairs.
- **Next:** leave out pairs with a star that looks double, give the made-up skies the hidden stars that remain, and read the weak pairs once more, rules first. Such a reading is not on the record.
- WBM11's sentence "Next: the masses of the light stars" is answered as far as the data on disk go. How to quote the wide pairs stays as WBM11 says: two readings that disagree, no answer.

Guess beforehand: A 0.7 and 0.9, "REDNESS IS MASS or CANNOT TELL": wrong. B "THE MASSES DO NOT FIT THE PAIRS": wrong by the letter, close pairs overcorrected as expected. C "IT STAYS": by the letter CANNOT TELL.

Files: `wbm12_lib.py`, `wbm12_colours.py`, `wbm12_power.py` (before the rules), `wbm12_A.py`, `wbm12_corr.py`, `wbm12_B.py`, `wbm12_C.py`, `wbm12_level.py`, afterwards `wbm12_twins.py`, `wbm12_share.py`, `wbm12_twin_size.py`, outputs beside them.
