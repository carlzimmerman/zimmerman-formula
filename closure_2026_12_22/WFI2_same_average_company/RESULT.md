# WFI2 result: at the same average company, do blue galaxies' companions move more slowly?

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. "Cold" means cold dark energy, never a particle. Footings are never pooled.

## Answer

**Probably, by about 9 per cent, and they do sit closer in. That does not decide between the law and halos.** (Corrected the same day, see the next section: the speeds are at 2.8 errors in one program and 4 in the other, which our own rule calls WEAKENED.)

At one point the law led every halo world tried by 29 to 33 in chi-square. **That lead is withdrawn as evidence for the law.** It came from the companions' places, and there the simulation used as the yardstick is wrong about the red galaxies that serve as the reference.

| Galaxies | What fits | What stays open |
|---|---|---|
| Red | the speeds of halos that hold what fell in (0.95 of the simulated pull, defensible 0.85 to 1.05) | the law on plain stars and gas falls short by about 2 |
| Blue | the law fed by 2 to 3 star masses, **or** late halos, **or** halos with about 0.6 of the mass | which of the three |

## Corrected for the two scales of the catalogue (addendum A5)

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

The sections below are as first written; where a number differs, this table holds.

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
- Nothing in the law says why red galaxies would hold what fell in and blue ones not.

## What would decide

1. The place of companions near blue and red galaxies from a survey that misses no close neighbours, so that "red ones lost theirs, blue ones kept theirs" can be tested by itself.
2. Star masses of blue and red galaxies on one scale to better than 0.1 dex. A5 repaired the scale between two sources of redshift, not a possible error between the colours: blue masses 0.1 dex too high would still cut the lead to 15, and to -4 together with a share of 0.3 lost near red hosts.
3. New sky. Everything here is one survey, looked at several times.

## Corrections to earlier statements of this lane

- A2 said the simulation's own colours hold a moderate link to concentration. It is 0.05; their links are recent growth (0.37) and halo mass (0.18).
- Red galaxies' need "6 to 8 star masses" is a rise with star mass: canonical about 3.5 to 5.5 at 4e10, 5 to 6 at 1e11, 7 to 9 and more above 2e11.
- A3's share for the deep blue hosts is noise.

Files: criteria, amendment, addenda A2 to A4, `DEPARTURES.md`, outputs `wfi2*.out`, second program and attack in `second_program/`. The second simulation is WFI3: by its rule Simba does not give the sky's slow, close companions either, moderately and FRAGILE.
