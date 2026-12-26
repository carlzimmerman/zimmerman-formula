# WBM1 result: every wide-pair result on one map. Together the pairs LEAN NEWTON on both footings, FRAGILE

2026-12-23. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never
pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first. All of it is after the fact. "The law" is the form without form B's screening; form B itself predicts Newton for wide pairs, so Newton here is
no win for it.

## The answer

| | canonical | alt |
|---|---|---|
| best single analysis ([WBM3](../WBM3_orbit_sizes_from_positions/RESULT.md)): errors from Newton / from the law | +0.5 / -3.5 | +0.7 / -4.0 |
| the same as a share of the law's boost (0 Newton, 1 the law) | 0.13 +- 0.25 | 0.14 +- 0.21 |
| the second, blind route, with the same orbit sizes | 0.35 +- 0.28 | 0.29 +- 0.24 |
| **joint word** | **LEANS NEWTON** | **LEANS NEWTON** |

- The best analysis alone would read FAVOURS NEWTON. The rules allow that word only if no attack moves it by one error. One does: with the orbit shapes published by others it
  moves by 1.6 errors, and then nothing can be told. So the word is LEANS, and it is FRAGILE.
- **What it hangs on:** how round the orbits of the widest pairs are. Not hidden stars, not masses, not Gaia's errors, not the near or the far sample.
- Everything here rests on the same 20,472 pairs, 2,881 of them with a pull below a0. It is one measurement, read in several ways.

## Part 1: the audit

273 rows from 248 folders, each checked against its program and output (`audit/B1.csv` to `B7.csv`).

| word | rows |
|---|---|
| stands | 45 |
| stands with a note | 98 |
| already corrected by a later page | 28 |
| **does not stand** | **19** |
| no reading of pairs (forecast, registration, review, theory) | 83 |

The 19, what holds instead, and draft corrections for the published notes they touch: [CORRECTIONS.md](CORRECTIONS.md). None changes a registered label. The checks were made by seven helpers. The faults that carry
weight, and those of the published notes, were looked at again by hand; the other rows rest on one reader.

**Two new faults, both in the catalogue all lanes share:**

1. **The registered value came from a lucky draw.** The last cut uses random trials with one seed. That seed gave 1.1375 / 1.1575 near; averaged over 200 other seeds it is 1.119 / 1.126, with a scatter of 0.011 /
   0.010; 6 of the 200 reach the registered value on canonical, none on alt. (Corrected 2026-12-24, WCN1: this page first said 1.110 / 1.120. That was one list made from many trials,
   which still turns on a few pairs.)
2. **The two stars' motions were subtracted as if north and east were the same directions at both.** For wide pairs that adds a speed that is not there. The data show it at 1.7 +- 0.8 (near) and 1.5 +- 0.3 (far)
   times the computed size. Mending it takes 0.02 off near and 0.01 off far.

## Part 2: the numbers again, blind

| route | near | far |
|---|---|---|
| middle speeds, same pairs, own program (gamma, canonical / alt) | 1.108 / 1.136; ours 1.110 / 1.145 | 1.024 / 1.030 with the motions mended |
| the same on its own choice of 8,002 pairs | 1.082 +- 0.037 / 1.100 +- 0.036 | |
| whole speeds and directions (boost B; the law is 0.16 / 0.19) | 0.013 +- 0.028 | 0.006 +- 0.025 |
| the same with WBM3's orbit sizes (put in afterwards by the lead, not blind) | 0.055 +- 0.031 | 0.057 +- 0.025 |

Both programs agree with ours inside the lines set beforehand. The second route's errors are statistical only; its author would add 0.03 to 0.05, and the shares in the first table
use 0.04. **It does not fully describe the pairs:** only 1 to 4 per cent of its made-up skies are as bad as the real one, and speeds split by direction fit worse than that.

## Part 3: the attacks

- **Can Newton look like a boost?** Yes, in four ways, all found and mended: the lucky draw, the motions, Gaia's parallax offset, and orbits that get rounder with separation. The last is the largest.
- **Can a boost look like Newton?** Only if far fewer hidden stars sit in the pairs with weak pull than in the others, which the data do not show, or if wide orbits are much rarer than assumed. That was tested in WBM3:
  they are rarer, and it is not enough.
- The outside recipe rebuilt in WBJ5 cannot see a boost at all; its number should not be quoted as evidence.

## Part 4: new tests

[WBM2](../WBM2_every_repair_at_once/RESULT.md) (every repair at once) and [WBM3](../WBM3_orbit_sizes_from_positions/RESULT.md) (orbit sizes from positions). Eighteen angles were
listed with their power (`open_angles/angles.md`). Not run, and why:

- **Hidden slow stars from Gaia's positions at each visit:** the best one left. The files for both stars of 7,187 near pairs are on disk, the control stars are not. A decision of 5 December allows only
  the full run, so it needs a new decision by Carl.
- **Wide pairs matched star by star with close ones:** strong (7 errors on paper), but blind to the same two questions of shape and hidden stars.
- The rest has under 3 errors of power or needs new data.

## What others find on DR4

No refereed paper yet. Notes and drafts give shares of the full boost of -0.02 +- 0.12, 0.00 +- 0.07, 0.15 +- 0.06 and 0.15 +- 0.21, and speeds of 1.07 (twice) and 1.13 times Newton's (`open_angles/literature.md`). Most
use many of the same stars.

## Loose ends

Pairs of middle brightness are fast in both samples (about 3 errors each). A strict cut on chance pairs raises the near value by 0.08, unexplained. The near and far halves of the far sample
still disagree (WBJ2). A pair in the outside sample of 36, HD 189760, is bent by an unseen star.

Guess beforehand: CANNOT TELL. Wrong.

Files: `audit/`, `blind_middle_speeds/`, `blind_whole_motion/`, `second_route_measured_sizes/`, `attack_on_the_boost/`, `attack_on_newton/`, `open_angles/`, `draw.py` and `frame.py` (the lead's own checks of the two faults), `page/` (the map as a
page: `index.html` with its data).
