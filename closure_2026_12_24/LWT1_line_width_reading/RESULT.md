# LWT1 result: the way line widths were read makes a large part of the gas-share trend; how much is left, two programs do not agree

2026-12-24. TEST lane, ideas 551 and 562 to 564 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md). Rules committed before any width of the fresh discs was read (9845061b82). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Canonical / alt never pooled. The law here acts on ordinary matter alone.

> **Note, 2026-12-26 ([STW1](../../closure_2026_12_25/STW1_same_discs_two_ways/RESULT.md), addendum A2, two programs):** how much is left is settled, on a mended list. FASHI loses broad lines, most where the line is weak, and that is where gas is scarce. With its listed shares as weights, a cut that does not look at a disc's own width, and star masses corrected for redshift, both programs and both slope readers agree: the law leaves -0.033 to -0.041, 0.9 to 1.6 full errors, and still HOLDS. Halos as heavy as bent light says leave +0.001 to +0.009; that lead turns round if star masses come from infrared light. The same builder also shows that the old rule from width to speed reads a0 low (addendum A3, FRAGILE). The words below are left as they were.

## Words
| | canonical | alt |
|---|---|---|
| first program, frozen rule on edge-on discs | TURNS ROUND, FRAGILE | THE READING CAN MAKE IT, FRAGILE |
| second program, blind, its own sealed rules | ALL LEFT, FRAGILE | ALL LEFT, FRAGILE |
| **lane word** | **NOT REPEATED** | **NOT REPEATED** |
| the law on widths, every group, both programs | HOLDS | HOLDS |

**Neither program's word should be quoted.** The first rests on a wrong step of mine, found only because the second disagreed (below). The second sets two different slope readers against each other, as its own report says.

**What both programs do agree on:**
1. **Reading widths as lines takes about 0.055 off the slope**, every time: real and made-up discs, every tilt, every slope reader. GSH1 had -0.062 / -0.065.
2. **What is left is -0.01 to -0.06** with star masses from r light (2 to 13 per cent per tenfold gas over stars). Where in that range hangs on how stray discs and mass errors are treated.
3. **Tilts do not make the trend.** It is the same at every viewing angle.
4. **The widths do not break the law**, because star masses are known too poorly. They do not favour it over halos either.

## Why the law itself asks for narrower lines in gas-rich discs
| slope on gas share at one ordinary mass, GSH1's own discs (`lwt1_after_why_*.out`) | canonical | alt |
|---|---|---|
| width seen | -0.055 | -0.055 |
| **width the law asks for** | **-0.045** | **-0.041** |
| edge speed the law asks for, at GSH1's ring | -0.016 | -0.014 |
| speed the law asks for far outside | 0 | 0 |

**Stars sit close in, gas lies far out.** Two discs of one ordinary mass turn equally fast only far outside. Nearer in, the star-rich one has more mass inside, turns faster, and the hydrogen there widens its line. Gravity need not care what the mass is made of; it cares where it lies. GSH1 used one rule from width to edge speed for all discs, which hides this.

## The wrong step
Dust and projection change listed star masses and sizes with tilt, so both programs put them on the level of discs at 45 to 60 degrees. Mine also **stretched the spread** of star masses edge-on by 17 per cent to match. That is right only if dust made the spread narrower. It did not (`lwt1_spread.out`): line widths, which dust cannot touch, have a narrower spread edge-on too (0.104 against 0.120 to 0.127 dex), and discs with steep light profiles fall from 36 to 13 per cent. Bulgy star-rich discs simply do not look thin enough to be counted as edge-on.

The stretch alone moves the edge-on slope by +0.035 on real discs (`lwt1_cross_real_E_*.out`). Made-up skies could not catch it: mine had no such choice of discs, and in the second program's the spread is hardly narrower, so there it moves the slope by -0.005 to +0.011 only.

**First program with that one step taken out** (`lwt1_right_*.out`, after the fact, no vote; canonical / alt):

| discs | n | the record's way | lines built, GSH1's reader | lines built, second program's reader |
|---|---|---|---|---|
| E edge-on, 80 to 90 | 2,940 | -0.063 / -0.066 | -0.007 / -0.011 | -0.020 / -0.024 |
| O 45 to 80, GSH1's own | 8,527 | -0.060 / -0.062 | -0.007 / -0.011 | -0.024 / -0.028 |
| L 30 to 45 | 5,039 | -0.065 / -0.068 | -0.009 / -0.013 | -0.020 / -0.024 |

Chance errors 0.003 to 0.005; reading errors 0.012 to 0.024; full errors about 0.023 to 0.029.

**Second program** (canonical / alt; reading error, full error):

| discs | the record's way | lines built, its sealed reader | the same with GSH1's reader and way with mass errors |
|---|---|---|---|
| E | -0.069 / -0.071 | -0.055 / -0.059 (0.013, 0.045) | -0.028 / -0.031 |
| O | -0.063 / -0.065 | -0.039 / -0.043 (0.014, 0.041) | -0.012 / -0.016 |
| L | -0.043 / -0.046 | -0.033 / -0.036 (0.029, 0.047) | -0.013 / -0.016 |

## Why a range is left
- **Stray discs.** Edge-on, 13 per cent of the gas-poorest fifth have lines far too narrow for their mass (4 to 5 per cent elsewhere). GSH1's reader keeps part of their weight and is pulled towards zero; the second program's drops them. This moves the slope by 0.010 to 0.019. Read by that second reader the old rule itself gives -0.08 to -0.12, not -0.06. What these strays are (hydrogen only near the middle, or a neighbour's hydrogen) is not known.
- **Errors in listed masses.** Two fair ways of undoing them differ by 0.006 to 0.015.
- **Star masses.** With W1 light nothing is left, or the sign turns, in both programs; the second puts that on W1 masses being about 0.2 dex heavier, and on one level it finds -0.03 to -0.06 again.

## The suspects
| idea | verdict |
|---|---|
| **551, the line follows the gas layout and the curve** | **yes, for about 0.055 of the slope** |
| 562, 563, tilts | **no.** Slope of the widths themselves from 30 degrees to edge-on, on one level: -0.058, -0.048, -0.047, -0.061, -0.056. A tilt error would die away edge-on. Picture and gas tilts lean apart by -0.003 +- 0.009 (157 discs) |
| 564, blurred pictures of small discs | **no.** The trend is weaker in small discs (width slope -0.028 under 7 arcsec against -0.057 and -0.051) |

## What stays
- **Slow edges in measured rotation curves** (-0.053 +- 0.021 on 192 galaxies in GSH1; A2, SWI2, SWI3) **and slow companions** (CGS1) use no widths. The puzzle is smaller, not gone.
- **In galaxies with a measured curve the widths lean as well**, in both programs: -0.072 +- 0.026 on 195 galaxies (first), -0.040 +- 0.012 (chance only) on 212 (second), canonical. Their last speeds lean more: -0.082 and -0.059. So it is not true that edges lag and widths do not. FASHI discs of like mass, gas and distance give -0.022 +- 0.009 (chance). Why the measured ones are worse is open: small numbers, curve tilts and a choice for much gas may all play in.
- **No win for the law.** Halos tied to star mass (Moster) come out 0.012 to 0.018 higher than the law, which is inside the full error.

## Other limits
1. GSH1's own discs had been read in an early version of this way (-0.016 / -0.020) before the rules, so only E and L were fresh.
2. Edge-on discs were a poor judge: tilts do nothing there, but the choice of thin discs does most. That choice was mine.
3. 21 rows on E, first program: canonical 9 TURNS ROUND, 11 NOTHING SURE LEFT, 1 CANNOT TELL; alt 3, 17, 1. All but the row without levelling carry the wrong step, so they show little. The same holds for the edge-on numbers in `lwt1_run_E_*` and, less, `lwt1_run_L_*`.
4. The line builder is sound in both programs: built from 253 (212) measured curves, widths come out within 0.01 dex with a lean of -0.003 +- 0.004 (+0.003 +- 0.004).
5. The second program's full error is twice mine, mostly from star masses. With my full error its edge-on slope would strain the law, at 2.4 / 2.6 errors.
6. Everything after the two words was done knowing both answers.

## What must change on record
- GSH1's word on line widths, **THE LAW BREAKS** at 3.3 / 3.4 errors, may not be quoted without this page. Its frozen word stays as the record of its rules. THQ1's gas-share part and CAR1's race on widths read widths the same way and need the same warning; they were not run again.
- Lanes that sized an effect against -0.062 on widths (GWP18, SNS1, FSA1, UGS1, SWJ1, DGT1) sized it against a number to which the reading adds about 0.055.
- Ideas 562, 563 and 564 are closed, 551 is answered in part. Not to be run again on these discs.
- What is left to ask: **why do the edges of measured gas-rich discs, and their companions, lag?** And what are the gas-poor discs with far too narrow lines?

Files: `FROZEN_CRITERIA.md`, `lwt1_lib.py`, `lwt1_pre.py`, `lwt1_sizes.py`, `lwt1.py` (first program, as frozen), `lwt1_after.py`, `lwt1_cross.py` (parts of the two programs swapped), `lwt1_spread.py`, `lwt1_right.py` (after the words), all with `.out` and `.json`; [second_program/REPORT.md](second_program/REPORT.md). Gas layouts kept in `_external_data/lwt1/`.

LWT1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
