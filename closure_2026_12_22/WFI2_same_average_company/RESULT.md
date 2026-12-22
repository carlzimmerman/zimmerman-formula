# WFI2 result: at the same average company, do blue galaxies' companions move more slowly?

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. "Cold" means cold dark energy, never a particle. Footings are never pooled.

## Answer

**At equal star mass, galaxies pull on their companions as hard as ordinary simulated halos do, within about 10 per cent on the average.** That is red and blue together, with no colour and no count of companions entering. Our two programs read 0.96 to 1.09 over the sky areas allowed; we give the error as 0.06, not the 0.02 of one setting.

**The old puzzle, "red galaxies need extra pull and blue ones do not", came in good part from how we compared.** All our tests set galaxies side by side at equal **number of companions**. The sky's red galaxies have fewer companions than the simulation's, so at equal number they were set beside lighter halos and looked too strong (1.15 to 1.22). At equal star mass that excess is gone (1.00 to 1.08). What is left is on the blue side: **blue galaxies sit in lighter halos**, by a factor of 2 to 3.

| at equal star mass, pull over what fell in | first program | second program (blind) |
|---|---|---|
| all galaxies, area 2720 | **1.02 +- 0.02** | **1.06 +- 0.02** |
| all, area 2600 / 3000 | 1.04 / 0.96 | 1.09 / 1.00 |
| all, distance scale repaired (see weak points) | close to its 3000 row, 0.96 | 1.00; with hosts weighted too 1.04 |
| word (A8) at 2720 / 2600 / 3000 | THE PULL IS ORDINARY at all three | ORDINARY / CANNOT TELL / ORDINARY: **HANGS ON THE AREA** |
| light / middle / heavy star masses, 2720 | 1.12 / 1.05 / 0.87 | 1.22 / 1.09 / 0.88 |
| red, colours tied to halo mass as the company ratio asks | 1.05 +- 0.02 | 1.08 +- 0.02 |
| blue, the same | 0.79 +- 0.04 | 0.84 +- 0.04 |
| halo mass blue over red that the speeds ask for | -0.46 dex [-0.49, -0.42], a poor fit (67 for 17) | not run |
| the same from published light bending | -0.35 +- 0.07 dex | |

- **Blue below red at equal star mass is the firm part:** 0.70 +- 0.03, at every area, and no strength of the colour link brings it to 1 (second program). Speeds and light bending agree on the ratio within 1.6 errors. Most of it sits in blue galaxies above log star mass 11.2 (0.50 +- 0.07).
- **It is an average, not a match class by class** (chi-square 33 and 48 for 8). The trend with star mass is 6.5 errors. Extra scatter of 0.2 dex in star mass, matched by number again, flattens it (-0.53 +- 0.08 to -0.26 +- 0.09; with the other repairs to -0.07 +- 0.09), so noisier star masses on the sky are the likeliest cause; nobody has measured that here.
- **Why red galaxies have fewer companions is not known:** swallowed, stripped below the cut, or never there. The simulation may simply make too many.
- **The law on plain stars does not do this.** At equal star mass all galaxies together ask for about 7 star masses (chi-square 50 for 8, a bad fit), red ones for 7 to 9. Blue ones alone are fitted with 1.6 to 2.0 (chi-square 10 for 8), and with 2.5 to 3.0 at equal company, weighed on their own.
- Halos that hold what fell in are also what the framework's cold field (cold dark energy, never a particle) is meant to give. These numbers do not choose between that and standard cosmology.
- **The law's lead stays withdrawn**, now with a reason: it was measured from a red curve on which sky and simulation disagree. With red galaxies put right it is +1 if blue ones lost no companions, 10 or 30 if they lost half as many or as many.

## Corrected for the sky area (addenda A6 to A8)

The lane took 3833 square degrees; the catalogue fills about **2720** (its own VMAX, one value at every redshift; bracket 2600 to 3000; `wfi2_a6_area.py`). Lane ENV1 noted it first. The number of galaxies per volume was 29 per cent too low, so simulated star masses were matched 0.03 to 0.3 dex too high and every galaxy was compared with too heavy a halo. The main program also loaded too few light simulated galaxies for the right area; that was found when a run stopped, and repaired before any number was read (`AMENDMENT_A6.md`).

Controls: the sky's own numbers are unchanged to the last digit; the new floors at the old area give the old words, x within 0.23 errors; all checks pass.

| | A5, area 3833 | **area 2720** | note |
|---|---|---|---|
| "slower at equal company" (ln) | -0.092 +- 0.033 | -0.094 +- 0.032 (2.9 errors) | WEAKENED, as before; second program 4 errors |
| "closer in" (ln) | +0.173 +- 0.039 | +0.174 +- 0.038 | STANDS |
| word, canonical | FOLLOWS THE KIND, by a hair | **FOLLOWS THE KIND**, x 0.12 +- 0.20 | six draws, three areas, three repairs and the second program agree |
| word, alt | FOLLOWS THE KIND | **FOLLOWS THE KIND**, x 0.03 +- 0.23 | the same |
| A4, speeds and places | NO HALO WORLD TRIED FITS | the same, median 44.3 for 18 (chance 5e-4), **HANGS ON THE DRAW** | first draw 33.4: NOT SETTLED |
| red galaxies at equal company, as observed (A3) | 0.99 +- 0.05 | **1.22 +- 0.07** | missing companions, see above: not to be carried as extra pull |
| UniverseMachine agrees with the sky on red places | 2 of 9 classes | 2 of 9 | |

**FOLLOWS THE KIND is not a win for the law.** The word says that blue companions are slower than red ones at equal company by what the law with 2 star masses would give. A8 shows that much of it comes from the red side of the comparison. A7 shows the same from the blue side: set beside simulated red galaxies of the same company, blue galaxies on the sky are nearly ordinary (pull 0.88 +- 0.05; with a mild late link 0.95 +- 0.06, chi-square 5.5 for 9).

**The random draw matters more than was said.** With nothing changed but the simulation's random numbers A4's best chi-square runs from 33 to 48. Earlier A4 numbers of one draw carry that spread.

**Weak points of A8.** Post hoc, one sky, one simulation (tuned to counts and clustering of galaxies, not to speeds). Most of what follows was found by the second program (`second_program_a8/`).

1. **Distance scale.** The sky's volumes use H0 70, the simulation's box 67.8, and numbers per volume were matched without converting. That is 10 per cent in number: 2720 acts like 2990. The fault is in the main program as well (checked: `C / 70` and `250 / .678`), and in all of WFI2 and WFI3. WFI2's words are the same at 3000.
2. **Hosts in crowded places lose their redshift more often** and are not weighted. Weighting them raises the second program's number to 1.10; with the distance scale repaired too and redshift errors added it is 1.04.
3. **The check covers one case only.** Simulated companions removed at random near red hosts leave the speeds alone (0.4 per cent). If those stripped most go first, the pull moves by 4 to 7 per cent.
4. **Inside and outside differ:** 1.15 +- 0.03 from 30 to 150 kpc, 0.95 +- 0.03 from 150 to 300. Not explained.
5. A true pull of 1.2 would read 1.15.

## Corrected for the two scales of the catalogue (addendum A5; area still 3833, so the section above holds where they differ)

Lane MSS1 found that star masses and red/blue labels of the DESI catalogue are on two scales. The programs were run again unedited on four copies of the catalogue (`ADDENDUM_A5.md` c75b27031f, committed before; `wfi2_a5.out`, `a5_corrected/`). The untouched copy gives the published numbers back exactly. The copy with masses **and** labels repaired gives the words.

| | published | corrected | second program, corrected |
|---|---|---|---|
| mean speed offset (ln) | -0.098 +- 0.030 | **-0.092 +- 0.033** | -0.099 +- 0.025 |
| mean place inside 150 of 500 kpc (ln) | +0.171 +- 0.035 | **+0.173 +- 0.039** | +0.171 +- 0.030 |
| word, canonical | BETWEEN THE TWO, x 0.28 +- 0.13 | **FOLLOWS THE KIND, HANGS ON THE REPAIR**, 0.27 +- 0.14 | BETWEEN THE TWO, 0.30 +- 0.13 |
| word, alt | FOLLOWS THE KIND, x 0.19 +- 0.15 | **FOLLOWS THE KIND**, 0.17 +- 0.16 | FOLLOWS THE KIND, 0.20 +- 0.15 |
| A4, speeds and places | NO HALO WORLD TRIED FITS, 47.2 for 18 | **the same**, 42.8 (chance 9e-4) | the same, 56.1 |
| law with one free number (canonical / alt) | 18.1 / 18.3 | 17.4 / 17.2 | 21.6 / 21.9 |
| lead of the law, red galaxies put right, blue lost none / half / as much | 6 / 15 / 30 (second program) | | 8 / 15 / 33 |
| blue halos with less mass (second program) | 0.61 (0.56 to 0.66) | | 0.62 (0.57 to 0.67), 20.1, still better than the law's 21.6 |
| red galaxies, mass f as observed | 0.97 +- 0.05 | 0.99 +- 0.05 | |

- **"Slower at equal company": WEAKENED** by the rule written before (3 errors in both programs wanted, 2.8 and 4.0 found). The offset hardly moved; its error grew.
- **"Closer in": STANDS** (4.4 and 5.7 errors).
- **The canonical word is a coin on its edge, not a gain for the law.** The lower edge of x, which decides, went from +0.018 to -0.004. With masses alone repaired it stays BETWEEN THE TWO (0.30 +- 0.13), with the blind program's masses too (0.33 +- 0.13), and the second program does not follow the change.
- **The law's lead stays withdrawn.** UniverseMachine still puts too many companions close to red galaxies (ln share, sky against simulation: -0.90 / -0.73, -0.90 / -0.76, -0.91 / -0.74 in the lightest class of the three samples). Put right, ordinary halos reach a chance of 0.11 to 0.15 (before 0.25 to 0.27).
- G_R of SDSS-redshift galaxies is not repaired, so the row "purer colours" still mixes scales.

The sections below are as first written; where a number differs, the tables above hold.

## The frozen test (speeds only)

Nine offsets of blue classes from the red curve of speed against company; weighted mean -0.098 +- 0.030, where ordinary halos expect +0.01 to +0.15.

- Canonical: **BETWEEN THE TWO**, x 0.28 +- 0.13 (0 = law fed by 2 star masses, 1 = halos holding what fell in).
- Alt: **FOLLOWS THE KIND**, x 0.19 +- 0.15.
- Ordinary halos on the frozen lines: chi-square 38.3 for 9.
- A second program, blind until its first output was saved, gives -0.102 +- 0.025 and the same words. "Not ordinary halos on the frozen lines" is safe; the finer word is not.

## What was tried afterwards (same sky, so post hoc)

1. **Late halos (A2)** explain the speeds alone: chi-square 35.0, 14.9, 4.4, 5.8 for a link of 0, 0.3, 0.6, 0.8.
2. **Weighing red galaxies (A3):** the frozen word "RED GALAXIES HOLD LESS" (0.82 +- 0.04) should not be carried; its put-back of missed neighbours was biased. Use 0.95, defensible 0.85 to 1.05.
3. **Speeds and places together (A4):** word **NO HALO WORLD TRIED FITS** (best chi-square 47.2 for 18, chance 2e-4; second program 58.7, 3e-6). The law with one free number: 18.1 / 18.3 for 17 (canonical / alt; second program 25.4 / 25.9, chance 0.11 / 0.10), only with 2 to 3 star masses. Plain stars and cold gas (1.15) do not fit.

## Why the lead is withdrawn

- **The yardstick is wrong where it matters.** The share of red galaxies' companions inside 150 of 500 kpc (`wfi2_red_share.out`, ln):

| sample | sky | UniverseMachine | Simba |
|---|---|---|---|
| near | -0.90 -0.97 -1.15 | -0.71 -0.92 -1.15 | -0.97 -0.94 -1.15 |
| far | -0.92 -1.01 -1.18 | -0.76 -0.88 -1.11 | -0.95 -0.98 -1.14 |
| deep | -0.91 -1.02 -1.19 | -0.74 -0.89 -1.08 | -0.92 -1.09 -1.25 |

  Errors 0.02 to 0.05 (sky), 0.01 to 0.03 (UniverseMachine), 0.04 to 0.12 (Simba). UniverseMachine holds too many, mostly inside 100 kpc. Simba, with gas and black holes, agrees with the sky, though its group finder may lose galaxies near centres, so the agreement could be partly luck.
- **With the red galaxies put right**, halos with a mild late link fit: chi-square 21.2 to 21.7 for 18, chance 0.25 to 0.27. The law's lead falls to about 6. This needs blue hosts to have lost no inner companions; if they lost half as much as red ones, halos reach a chance of only 0.011 and the lead is 15; if as much, 30.
- **Blue star masses 0.1 dex too high** also cut the lead, to 14; with a share of 0.3 lost near red hosts it is -4 to -5.
- **Lighter blue halos** (0.61 of the mass, 0.56 to 0.66) fit better than the law, 20.6 against 25.4. Gas loss alone should not remove that much (recalled, not looked up).
- Judging blue and red shares one by one (27 numbers), nothing fits: halos 63.3, law 48.5.
- The law makes no prediction for places; it was given the simulation's. Red hosts stayed on simulated halos in every "law" world, so it is half a theory.

Chance is not the reason: 400 made-up skies from five halo worlds never gave a lead above +4.4.

## Beside it: light bending on fresh sky (FSK1)

Star masses the law must be fed: all red 2.75 [1.69, 4.18], blue 1.20 [0.47, 2.35], crowded quarter 3.9. Blue galaxies need less by light as well as by speed. RGX1's 7.9 is not used.

## What costs the framework

- Rule 6, which sorts by speed, does not hold for red galaxies: they are slower than v* and still need the extra mass.
- At equal star mass red and blue galaxies together need about 7 times their stars under the law (A8). The law has no reason for the difference between them; halos have one, blue galaxies sit in lighter ones.

## What would decide

1. The place of companions near blue and red galaxies from a survey that misses no close neighbours, so that "red ones lost theirs, blue ones kept theirs" can be tested by itself.
2. Star masses of blue and red galaxies on one scale to better than 0.1 dex. A5 repaired the scale between two sources of redshift, not a possible error between the colours: blue masses 0.1 dex too high would still cut the lead to 15, and to -4 together with a share of 0.3 lost near red hosts.
3. New sky. Everything here is one survey, looked at several times.

## Corrections to earlier statements of this lane

- A2 said the simulation's own colours hold a moderate link to concentration. It is 0.05; their links are recent growth (0.37) and halo mass (0.18).
- Red galaxies' need "6 to 8 star masses" is a rise with star mass: canonical about 3.5 to 5.5 at 4e10, 5 to 6 at 1e11, 7 to 9 and more above 2e11.
- A3's share for the deep blue hosts is noise.

Files: criteria, amendments, addenda A2 to A8, `a6_area/` (outputs at every area and draw), `second_program_a8/` (blind), `DEPARTURES.md`, outputs `wfi2*.out`, second program and attack in `second_program/`. The second simulation is WFI3: by its rule Simba does not give the sky's slow, close companions either, moderately and FRAGILE.
