# GSP1: is gas share the cause of slower spin, or a passenger? Leans PASSENGER. After the fact, one program, no blind repeat, so no verdict

2026-12-22, saved and rerun 2026-12-23. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are computed apart, never pooled.
There was no frozen page before these numbers. They look again at lane GSH1's discs after its result was known. Read them as a lead.

## The question

GSH1 found that at equal ordinary mass gas-rich discs turn slower than the law on ordinary matter alone allows. Does the gas itself matter, or does gas share only travel with something else?

## The answer

Compared at equal ordinary mass, star size and colour, most of the gas effect goes away. Colour is a rough age clock: blue discs have made fewer stars from their gas so far.

Speed change for each tenfold rise in gas over stars, against the law, canonical (alt in brackets):

| sample | gas share alone | beside star size and colour |
|---|---|---|
| FASHI, 8,504 discs, line widths | -13.7 per cent (-13.9) | -5.4 per cent (-6.0) |
| ALFALFA, 3,486 discs, line widths, another colour | -15.1 (-16.2) | -7.3 (-8.6) |
| measured rotation curves, 164 discs, at the edge | -10.1 +- 4 (-10.3) | -1.8 +- 5 (-1.4) |

- **Colour carries the rest.** At equal mass, size and gas share a disc redder by 0.2 mag turns about 9 per cent faster (slope +0.188 +- 0.013 dex per mag).
- **The method can tell the two apart.** With a planted gas effect the program finds it beside size and colour (-0.071 for a planted -0.063). With planted size and colour effects only, gas share falls to -0.001, or to -0.015 when size and colour are blurred by their errors.
- **For the law:** acting on stars and gas alone it has nowhere to keep a disc's history. A halo or a cold component does. That does not favour form B over ordinary halos, and halos tied to star mass miss the colour effect too (+0.170).

## What could change it

- **Star masses.** If red stars are heavier than assumed, the colour effect shrinks: with the colour slope about doubled (0.8 added to 0.755) it falls from +0.185 to +0.074. Removing all of it takes about three times the slope.
- **What is left of the gas effect** (5 to 7 per cent in line widths) is many chance errors from zero, but only about 1.3 to 2.0 errors if GSH1's own error is used, which is mostly calibration (its slope of -0.063 stood at 3.3 errors).
- **Not blind, no second program.** Errors in the tables are chance errors only.

## What would decide

Ages from spectra in place of colour, since they hang less on the star masses, with the page frozen first and a blind second program. Not started.

## Files

`gsp1_driver.py` (FASHI, with the planted controls), `gsp1_alfalfa.py`, `gsp1_resolved.py` (measured curves), `gsp1_star_mass_slope.py`; one `.out` each. They read the programs and tables of GSH1, DSC1, DSC2 and APF1 beside this folder; about 100 seconds together.
