# SWI3 result: were the edges of gas-rich discs read too slow? CANNOT TELL, canonical and alt

2026-12-23. **Information only: adopts nothing, moves no gate word, changes no word of SWI2.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed before any real edge was measured. One program; by the rules no second one follows a CANNOT TELL.

SWI2 found that the law on ordinary matter alone misses the edges of gas-rich discs. Its closest way out was that those edge speeds were read too slow. Here the edges of 36 of its galaxies (13 SPARC, 23 WALLABY) are measured again on public gas maps, with an outer disc that may bend.

## Numbers

| | |
|---|---|
| lean of the edge number with gas share, dex per factor ten (above zero: gas-rich edges were read too slow) | **+0.019 +- 0.030** |
| lean that would turn SWI2's word into CANNOT TELL | 0.024 (alt 0.030) |
| lean that would take SWI2's whole trend away | 0.045 (alt 0.051) |
| edge number of all galaxies: middle, spread of one galaxy | +0.010, 0.039 dex |

The error is as large as the fault looked for. Zero, the fault that would undo SWI2's word and the whole trend all lie within one error of the lean. **The way out stays open, exactly as SWI2 left it.** The lean above zero is no hint: it is 0.6 of an error.

SWI2's slope with this lean and its error joined would be -0.026 +- 0.032 (canonical) and -0.032 +- 0.032 (alt). That says how little these maps know, not that the slope is gone.

## Rows

Word: CANNOT TELL, FRAGILE only through r9 (one side of the discs alone: NOT THE WHOLE TREND). Flat discs give -0.011 +- 0.033, bends twice as free +0.030 +- 0.034, SPARC alone +0.029 +- 0.054, WALLABY alone +0.012 +- 0.047.

## What can be said

- On the whole the published edge speeds stand: the new ones lie 2 per cent higher in the middle, with 9 per cent of spread for one galaxy.
- The two sides of a disc differ at the edge by 0.021 dex either way of their middle, with no sign of more in gas-rich discs.

## A fault that is not explained

In **all 23** WALLABY galaxies the fit bends the outer disc towards edge-on, by 6 degrees on the mean (10 of 13 in SPARC). Nature does not bend discs one way. On made-up cubes with bends at random the same fit finds none on the mean, also with a gas layer three times as thick (`swi3_after.out`). So something in the real maps, not known, looks like a bend. The bends of this lane are not to be quoted. The word does not hang on them: flat discs give the same.

## What would settle it

The lean must be known to about 0.010. At the scatter seen here that takes some 300 galaxies with good maps, where 47 of SWI2's have any public map. BIG-SPARC (about 4,000 galaxies, not released) could do it. This lane is not run again on these galaxies.

## Files

`swi3_fetch.py`, `swi3.py` (look, fake, power, run, word), `swi3_cube.py` (whole made-up cubes), `swi3_after.py` (after the fact), one `.out` each, `swi3_run_*.json`, `DEPARTURES.md`. Maps: THINGS (Walter et al. 2008), HALOGAS DR1 (Heald et al. 2011; Zenodo 3715549), WALLABY pilot releases 1 and 2 (Westmeier et al. 2022, Deg et al. 2022, Murugeshan et al. 2024).
