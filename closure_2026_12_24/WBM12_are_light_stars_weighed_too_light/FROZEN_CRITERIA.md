# WBM12 rules, fixed before any reading: are the light and red stars weighed too light?

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The wide pairs are those of WBM2 to WBM11: whatever comes out is **no new evidence** for or against a boost. Form B predicts Newton for wide pairs, so Newton is no win for it.

## Why

WBM11 found that in the old far pairs light pairs move too fast, and that red pairs are fast everywhere. Too small masses for such stars would do that. WBM11 called this untested. **That was too strong.** Three lanes on the record touch it:

- BMS1 (2026-12-02): Gaia DR4's own double-lined stars with full orbits are measured 9 to 13 per cent lighter than our formula says for MG 3 to 7, equal at MG 7 to 8, 9 per cent heavier at MG 8 to 9 (14 stars). Beyond MG 9 there is nothing (9 stars).
- WMC1 (2026-12-03): those masses remove the difference between light and heavy pairs; NO WORD, because most fainter stars lie beyond MG 9.
- WBM9 (2026-12-24): redness goes with speed (0.6 to 1.5 in ln mass per mag); correcting for it from the pairs' own speeds did not bring the two readings together.

New here: (A) redness against **measured** masses; (B) do measured masses remove the trend with mass in all lists; (C) the weak pairs with measured masses, on WBM11's skies; (K) infrared light for the light stars, **which needs a download and waits for Carl's yes**.

## Data

- Measured masses: `closure_2026_12_02/BMS1_binary_mass_scale_and_veto/data/bms1_dr4_masses.fits`, BMS1's selection without its colour window, light ratio given: 310 systems, 114 with both stars at MG 4.5 to 8.5.
- Pairs: the six lists of WBM11, 102,504 pairs. Strong = pull above 4 a0 (canonical value, for all).
- Excess = colour minus the middle colour at that brightness (WBM11's line, both stars of all lists), cut at 0.3 mag. For a system seen as one: its colour minus the colour two stars on the line would have together (`wbm12_colours.py`).

## A. Is redness mass?

- b_orbit: slope of ln(measured mass of the system / formula) on excess, with a level and a slope in brightness free, both stars at MG 4.5 to 8.5. Error: 400 resamplings.
- b_pairs: slope of ln mass on excess that the strong pairs' speeds ask for, all six lists, both stars at MG 4.5 to 8.5, with one level per list and slopes in brightness and in error over orbital speed free. Error: 60 resamplings.
- Tried first on made-up masses (`wbm12_power.py`): planted 0, 0.7, 1.5 come back as -0.01, 0.65, 1.53, each +- 0.28.

Words:
- **REDNESS IS MASS:** b_orbit above 0 by at least 2.5 errors and within 2 joint errors of b_pairs.
- **NOT MASS ALONE:** b_pairs above b_orbit by at least 2.5 joint errors.
- **CANNOT TELL:** else.

Rows: both stars beyond MG 5; excess below 0.2; stated error of ln mass below 0.15; one star may be brighter than MG 4.5 (down to 2; evolved stars, no vote); pairs with RUWE below 1.05; old lists only; new lists only. FRAGILE if a voting row changes the word.

## B. Do measured masses remove the trend with mass?

- Correction r(MG): BMS1's seven steps, straight lines between their middles, flat beyond (as WMC1), plus b_orbit x excess if A finds b_orbit above 0 by 2 errors, else no colour term.
- Read as in WBM11 (`wbm11_driver.py`): slope of ln speed on ln mass with error, distance and separation free, strong pairs, for old wide near, old wide far, old close, new wide, new close. Before, known: -0.097 +- 0.051, -0.146 +- 0.036, -0.024 +- 0.015, -0.033 +- 0.020; new close was not read.
- chi2 of the five slopes against 0, before and after. The spread of BMS1's steps is added (32 draws).

Words: **THE TREND GOES** if chi2 after is below 11.1 (5 per cent for 5) and below half of before; **THE MASSES DO NOT FIT THE PAIRS** if chi2 after is larger than before and above 11.1; else **IN PART**.
Known beforehand: the slopes before, BMS1's steps. From those I expect the close pairs to be overcorrected.

Row: does the level fit? Middle ln speed of each list over made-up pairs with hidden stars (WBM11 B), before and after. No word.

## C. The weak pairs with measured masses

WBM11 part C once more, its skies `main` unchanged; the real pairs' masses times r. The fit gets new pulls and speeds; the matched reading new speeds and the same partners. Words as in WBM11: the difference matched minus fit in its own errors, both footings: **GONE** below 2, **IT STAYS** from 2.5 on, else CANNOT TELL. The fit: half the range of WBM11's rows and of the rows here are added in squares; LEANS / FAVOURS / CANNOT TELL as there.

Rows: no colour term; straight on beyond MG 8.5 instead of flat (up to MG 11.1); the pairs' own slopes (b_pairs and their slope in brightness) instead of the orbits'; the shape only (level taken out).

## K. The light stars in infrared light (not run until the download is allowed)

- **What is needed:** 2MASS J, H, K with errors and quality flags, and AllWISE W1, for the 205,008 stars of the six lists, by sky position at the epoch of 2MASS, from CDS (X-Match, tables II/246 and II/328), about 20 to 30 MB; and the mass formula in K light of Mann et al. 2019 (ApJ 871, 63), made from 62 double stars with measured orbits, good to 2 to 3 per cent from 0.075 to 0.70 solar masses, hardly touched by metals. Only sky positions leave this computer.
- Stars used: K better than 0.1 mag, no quality flag, partner farther than 5 arcsec, M_K between 4.5 and 9. Pairs used: both stars have such a mass, or the brighter one is above 0.70 solar masses and keeps ours.
- **K1. Are they weighed too light?** Middle of ln(infrared mass / our mass) for MG 9 to 11: **TOO LIGHT** if above +0.05, **TOO HEAVY** if below -0.05, **ABOUT RIGHT** between; 0.03 of formula error stands beside it, and a value within 0.03 of a line is FRAGILE.
- **K2. Is redness mass, for light stars?** b_infrared: slope of ln(infrared mass / our mass) on excess, MG 8 to 11, against b_pairs in the same range. Words of A.
- **K3.** Part B and **K4** part C with infrared masses where they exist. Words of B and C.
- Trap named now: a hidden star adds infrared light too, so infrared masses count part of its mass. K2 cannot tell that part from metals; low RUWE is a row.
- Stars near the faint limit of 2MASS are seen only when bright: K1 is repeated with the limit set one magnitude brighter.

## Order

These rules are committed alone. Then A, B, C. A second program, written blind from these rules, does A and B before it sees any result. K starts only on Carl's word; its rules stay as they are here.

## Guess

A: b_orbit 0.7, b_pairs 0.9, REDNESS IS MASS or CANNOT TELL. B: THE MASSES DO NOT FIT THE PAIRS (close pairs overcorrected). C: IT STAYS.
