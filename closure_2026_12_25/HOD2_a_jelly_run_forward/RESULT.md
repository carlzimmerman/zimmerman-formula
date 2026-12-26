# HOD2 result: a dark energy that remembers its shape sags beside a growing disc, but not all the way. Alt: IT HOLDS IN TIME, FRAGILE and NOT SETTLED, with 3 of 4 growths and none to spare. Canonical: HALF WAY, by a hair on the finest grid

2026-12-25. [Page](FROZEN_CRITERIA.md) 98eda5009c (alone, before the programs), [departures](DEPARTURES.md), addenda [A](ADDENDUM_A.md), [B](ADDENDUM_B.md) and [C](ADDENDUM_C.md) (each alone, before its runs), numbers in [`hod2_grade.out`](hod2_grade.out) and [`hod2_compare.out`](hod2_compare.out), every run in [`inputs/runs.txt`](inputs/runs.txt). Blind second program: [HOD2B](../HOD2B_blind_jelly/RESULT_BLIND.md). **Adopts nothing, moves no gate word.** kappa = 1/2 and 5.41 FITTED; the stiffness (1), the speed at which the shape is set (30 km/s), K, q and w_b by hand. Footings canonical / alt, never pooled.

**The question.** As a fluid the cold dark energy lies down on the disc of a growing galaxy, and the Milky Way speaks against that ([FDS1](../../closure_2026_12_24/FDS1_flat_disc_run_forward/RESULT.md)). At rest, a charge that remembers its shape would stay up ([JLY1](../../closure_2026_12_24/JLY1_calm_charge_that_holds_its_shape/RESULT.md)). Does it stay up while the galaxy grows?

## The words, by the page

Share: 0 round, 1 flat on the disc. Chi-square of one Milky Way with free ordinary matter, 46 numbers. The fluid has 67.4 / 65.5, an ordinary halo 39.4.

| supply, growth | canonical | alt |
|---|---|---|
| 20, 1 | 0.90, 61.3 FAILS | 0.84, 55.0 STRAINED |
| 20, 0.5 | 0.37, 49.0 FAILS (3.05 errors at 20 kpc, line 3) | 0.34, 39.7 DOES IT |
| 60, 1 | 0.61, 50.5 STRAINED | 0.50, 46.4 DOES IT |
| 60, 0.5 | 0.38, 47.6 STRAINED | 0.32, 40.9 DOES IT |
| **word** | **HALF WAY** (2 of 4) | **IT HOLDS IN TIME** (4 of 4) |

**These numbers flatter the jelly.** See the next section before quoting any of them.

## The grid of the vote was too coarse

| alt | 0.9 kpc (voted) | 0.6 kpc | 0.4 kpc |
|---|---|---|---|
| 20, 1 | 0.84, 55.0 ~ | 0.96, 64.2 FAILS | not run, counted as failed |
| 20, 0.5 | 0.34, 39.7 + | 0.56, 46.0 + | 0.62, 50.5 ~ |
| 60, 1 | 0.50, 46.4 + | 0.54, 47.7 + | 0.69, 49.7 + |
| 60, 0.5 | 0.32, 40.9 + | 0.41, 43.1 ~ | 0.62, 45.4 + |

(+ ONE MILKY WAY DOES IT, ~ STRAINED.) By the addenda's lines the alt word stands at 0.6 and at 0.4 kpc, 3 of 4 each time. It is **NOT SETTLED**: a share still moves by 0.21 in the last step, line 0.10. Twice the bits at 0.6 kpc give the same share (0.56), so it is the grid's spacing, not the number of bits.

**Beside, no line hangs on it:** supply 20, growth 0.5 at 0.3 kpc (four times the bits, half the step): share 0.67, chi-square 50.0, STRAINED. So 0.34, 0.56, 0.62, 0.67 from 0.9 to 0.3 kpc: the climb slows, and the blind program has 0.67. In this one growth the answer seems to be settling near 0.7.

**Canonical on the finest grid** ([addendum C](ADDENDUM_C.md), committed alone before three of its four runs; it could only lower the word):

| canonical | 0.9 kpc (voted) | 0.6 kpc | 0.4 kpc |
|---|---|---|---|
| 20, 1 | 0.90, 61.3 FAILS | 0.93, 65.0 ~ | 0.96, 62.7 FAILS |
| 20, 0.5 | 0.37, 49.0 FAILS | 0.47, 51.2 FAILS | 0.74, 59.7 FAILS |
| 60, 1 | 0.61, 50.5 ~ | not run | 0.79, 55.8 ~ (worst 2.9, line 3) |
| 60, 0.5 | 0.38, 47.6 ~ | not run | 0.77, 58.6 ~ (worst 2.9) |

2 of 4 pass, mean chi-square 59.2 where IT GIVES WAY begins above 60: **HALF WAY stays, by a hair.** The plain fluid has 67.4.

**Finer is not surely truer.** The blind program's author found that a fine grid with too few bits in a cell softens the charge falsely. Here at rest 0.6 and 0.4 kpc agree, and twice the bits at 0.6 kpc change nothing; at 0.4 kpc the bits were not doubled, and the run at 0.3 kpc has about as many bits in a cell as the one at 0.4. So the drift may be the coarse grid's false stiffness, the fine grid's false softness, or some of both.

## The blind second program

Lines fixed in its brief: shares within 0.15, strengths within 0.05. It ran supply 20 only.

| | second program | voted grid | finer grids |
|---|---|---|---|
| canonical, 1 | 0.95, FAILS 65.0 | 0.90 AGREE | 0.93 AGREE |
| canonical, 0.5 | 0.71, FAILS 57.3 | 0.37 **DO NOT AGREE** | 0.47 at 0.6 kpc **DOES NOT**, 0.74 at 0.4 kpc AGREE |
| alt, 1 | 1.02, FAILS 61.8 | 0.84 **DO NOT AGREE** | 0.96 AGREE |
| alt, 0.5 | 0.67, STRAINED 52.8 | 0.34 **DO NOT AGREE** | 0.56 and 0.62 AGREE |

So the voted grid is contradicted in 3 of 4. The 0.6 kpc grid agrees in 3 of 4 and the 0.4 kpc grid in both pairs there are. (**Corrected 2026-12-25:** this page and its commit message first said that the finer grids agree in every pair; the canonical run at 0.6 kpc, which came in later, does not.) Its own numbers do not climb further on a finer grid (0.65, 0.71, 0.68 at 0.9, 0.6 and 0.45 kpc, canonical, 0.5). Its author warns that its runs wander by as much as the lines, most of all at growth 1.

**What that leaves of the alt word.** Three growths must pass and only three do. The second program has seen one of them (20, 0.5: passes, STRAINED). The two with supply 60 rest on the first program alone.

## Attempts to break it (supply 20, growth 1, page's rows)

| row | canonical (voted: FAILS) | alt (voted: STRAINED) |
|---|---|---|
| stiffness 0.3 | 1.02, FAILS | 0.89, STRAINED |
| stiffness 3 | 0.80, FAILS | 0.88, STRAINED |
| shape set at 15 km/s | 0.97, FAILS | 0.93, STRAINED |
| shape set at 60 km/s | 0.36, FAILS | 0.45, DOES IT |
| twice the bits | 0.90, FAILS | 0.78, STRAINED |
| elastic grid 0.6 kpc | 0.93, STRAINED | 0.96, **FAILS** |
| disc late (round 6, spread 2.5) | 0.43, STRAINED | 0.42, DOES IT |
| disc slow (round 6, spread 10) | 0.46, STRAINED | 0.53, DOES IT |
| a third of the meetings | 1.04, FAILS | 1.14, **FAILS** |

A third of the meetings fails in 2 of the 3 alt growths tried (addendum A): it turns the word. Other random numbers give 0.80 and 0.76 where the vote has 0.84. Of MWF1's own seven rows one turns the alt word: a disc of 2.64 +- 0.13 kpc (2 of 4; an ordinary halo is STRAINED there). All rows were run on the coarse grid.

## Known answers

11 of 11 pass: no stiffness gives the fluid back (1.000); stress against the slope of the energy 4e-8; set round and the disc grown afterwards 0.21 / 0.20 where the solution at rest has 0.19 / 0.18, and 0.01 when very stiff; round ordinary matter on the galaxy law within 0.03 dex; with every touch setting the shape afresh the charge lies down (1.08 / 1.05). **They did not catch the coarse grid**: at rest 0.6 and 0.4 kpc agree, in a growing galaxy they do not.

## What it means

- Remembering a shape helps: on the finest grid and in the second program the share is 0.6 to 0.7 where the halo was there first, against 1.00 for the fluid.
- What decides is **which came first**. If the disc comes after most of the halo, the charge has set round. If much still falls in, fast arrivals set it afresh with the disc already there.
- It is no cure yet. The stiffness, the setting speed and the rate of meetings are put in by hand, and the word turns with the last of them. The canonical footing does not hold.
- One galaxy only. Clusters, satellites and meeting halos have not been tried with it.

**Expected beforehand:** canonical HOLDS 0.35, HALF WAY 0.35; alt HOLDS 0.65.

Termination line: HOD2; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
