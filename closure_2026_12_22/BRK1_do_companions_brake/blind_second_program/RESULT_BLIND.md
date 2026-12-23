# BRK1, second program (blind): how hard are companions braked?

2026-12-22. Written from `FROZEN_CRITERIA.md` alone; no other file of the lane was opened, nor its big files, nor the last part of `wfi5_main.out`. The WFI5 library reads the catalogues; everything else is new. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No footing enters. "Cold" means cold dark energy.

## Words
1. **BRAKING SEEN [FRAGILE]**
2. **LIKE AN ORDINARY HALO** (main fit alone: the same)
3. **IT CANNOT** (weak braking does not save the halos that light asks for)

## Main fit
f = braking over that of an ordinary halo with the same pull. "Worse" = chi-square plus ln determinant, best o and h each time.

| | |
|---|---|
| best f | **1.12**; 1 error 0.99 to 1.26, 2 errors 0.88 to 1.39, 3 errors 0.68 to 1.56 |
| fit | chi-square 154 for 152 cells, chance 0.33, with 10 per cent per cell (no raise needed) |
| share of orphans that is real, o | 0.61 |
| halos against the simulation's, h (hosts 10.6-10.9 / 10.9-11.2 / 11.2-11.7) | +0.02 / 0.00 / -0.15 dex |
| no braking at all | worse by 36 |
| the host's stars only | worse by 35 |
| the host's stars ten times over | worse by 29 |
| light's halos (-0.33 / -0.23 / -0.47) | worse by 593 at the best f, which is 0; by 1320 at f = 1 |

## Rows

| row | best f (3 errors) | worse: none / stars / stars x 10 | light's halos |
|---|---|---|---|
| constant / 1.5 | 1.48 (0.76-2.09) | **11 / 12 / 9** | 698 |
| constant x 1.5 | 0.93 (0.61-1.35) | 73 / 72 / 59 | 568 |
| tides half / 1.5 times | 0.87 / 1.15 | 51 / 47 / 31; **25 / 28 / 24** | 616; 607 |
| lost at 0.006 / 0.05 | 1.12 / 1.14 | 43 / 42 / 31; 36 / 37 / 30 | 594; 594 |
| area 2600 / 3000 | 1.13 / 1.13 | 49 / 49 / 41; 43 / 43 / 34 | 635; 525 |
| hosts not weighted | 1.15 | 42 / 42 / 34 | 570 |
| from 60 kpc | 1.10 (0.45-1.81) | 35 / 35 / **23** | 579 |
| from 100 kpc | 1.25 (0.44-2.19) | 36 / 34 / **just under 25** | 511 |
| no companions above 10.9 | 1.34 (0.83-1.94) | 55 / 55 / 47 | 607 |
| common errors 15 per cent | 1.03 (0.43-1.53) | 30 / 28 / **19** | 565 |
| Simba (per cell 15 per cent) | 1.13 (0.82-1.50) | 303 / 296 / 249 | 101 |

Bold = below 25, which makes word 1 fragile. My constant rows are x 0.67 and x 1.5; the criteria's (0.44 and 1.0 against 0.63) are x 0.70 and x 1.59.

Without a word: red hosts f 1.06, no braking worse by only 4; blue hosts 2.10, worse by 95. Near / far / deep sample 1.30 / 1.12 / 1.17, worse by 18 / 17 / 2. **By host class: 10.6-10.9 f 1.10, worse by 34; 10.9-11.2 f 0.48, worse by 7; 11.2-11.7 f 0, no braking fits as well as anything (halos -0.39 dex).** The verdict against no braking comes mostly from the lightest hosts.

## Known answers, before the sky
The library's files of pairs were built first; from them only the number and star masses of the lone hosts were read until all of these were done.
1. **Orbit code.** Closest approaches right to 0.1 per cent; a circular orbit sinks within about 6 per cent of the textbook time. The published merging times of Boylan-Kolchin et al. 2008 need 0.55 to 0.75 of my full braking.
2. **UniverseMachine's own satellites.** Tides were set so that the median mass left matches the simulation's. **My constant is 0.53** (satellites the simulation follows, arrivals as published; spread 0.42 in ln, mostly inside 0.2 virial radii); with all orphans 0.41. f is counted from 0.53.
3. **Planted answers** (three draws each): f 0 came back 0.07 / 0 / 0; 0.35 as 0.26 / 0.42 / 0.28; 1 as 1.14 / 0.82 / 0.97; 1 with light's halos as 0.89 / 0.70 / 1.24; 2.5 as 2.2 / 2.6 / 2.2. h came back within about 0.05 dex, once 0.10.

## What failed and was repaired
- The first comparison with the simulation used cells where its public catalogue is empty (small halos) and near-equal mergers, and gave no sensible constant. Now: companions' halos above 1e11, mass ratio below 0.5.
- Two programming slips of mine, both before the fit they touch: a rounding fault that put blanks in the first table, and a lost line that stopped a later row.
- Orbit noise made steps of about 5 in the curve of f (seen after the first sky fit; an extra row, the main table keeps its first orbits). Four times as many orbits: f 1.14, worse by 38 / 38 / 32; with the constant / 1.5, 14 / 15 / 12. No word changes.
- The best f is read between grid points by a parabola (after the first fit; it moved f from 1.14 to 1.12).

## A finding about h, not repaired in the main fit
Reweighting hosts at equal star mass, as the criteria say, makes companions fall as about halo mass to the power 1.7 for light hosts. Giving the same galaxies lighter halos and finding the lone ones again gives about 0.8. This was seen before the sky; the row for it was written after the first sky fit, so it is an extra and carries no word.

With hosts found again: f 1.17 (3 errors 0.90 to 1.52), chi-square 154 for 151 cells, no-braking worlds worse by 99 / 101 / 87, light's halos worse by **90, not 593**, at f 0.42. All eight rows tried this way keep the no-braking worlds worse by 49 or more and light's halos by 41 or more. So the words stand and word 1 would not be fragile there, but the size of 593 belongs to the method. The heaviest hosts alone still allow no braking.

## Weak points
- For the heaviest hosts weak braking and lighter halos trade against each other; only the lighter hosts break the tie.
- Word 1 leans on my constant: at two thirds of it the no-braking worlds are worse by only 9 to 12.
- UniverseMachine carries the count at f = 1. Mean growth, no scatter in history, round halos.
- Published merging times in place of my orbits give f 1.53 (3 errors 0.73 to 2.43), no braking worse by 86: the same words, but f moves by a third.
- The widths of the wings of the arrival speeds were taken from memory of the published table.
- For a pure law with no cold part, growth is not worked out, so word 1 is conditional for it, as the criteria say.

Programs: `bb_common.py`, `bb_orbit.c`, `bb_model.py`, `bb_check_orbit.py`, `bb_known1.py`, `bb_family.py`, `bb_counts.py`, `bb_fit.py`, `bb_known2.py`, `bb_main.py`, `bb_again.py`; outputs `.out` and `.json` beside them.

Termination line: BRK1 second program; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
