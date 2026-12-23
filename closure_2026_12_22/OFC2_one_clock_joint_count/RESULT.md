# OFC2 result: one standing clock, equally stiff everywhere today, does not fit clusters, heavy galaxies and lone pairs together

2026-12-22. Criteria 3b1fbccba2, committed alone, **not blind**: each row was known to be strained before. Main program e12c6b82b8, count 3650a52569; blind second program fafac433f1; hostile review in `review/`, its faults taken in below. `DEPARTURES.md`.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Pairs of numbers are canonical / alt, never pooled. Cold dark energy, never a particle.

## Answer

Form B's equation has one free number for its halos: how stiff its clock is. Three kinds of data each want something else from it.

- **Lone pairs of galaxies** fall towards each other as ordinary masses do. That asks for a stiff clock.
- **Heavy galaxies** would turn too fast far out if the clock were stiff. That asks for a soft one.
- **Clusters** have a heavy centre and a wide outskirt at once. No stiffness gives both; near the galaxies' values the misfit is large.

Each alone is strained, 3 to 5 errors. **Counted together, the best stiffness of form B's own clock (n = 1) is still 6.3 / 6.9 errors away.** By the frozen line that is SHUT. It is a count of three strained rows, designed after they were known: **weaker than one clean exclusion.**

## Words

| | canonical | alt |
|---|---|---|
| **Form B's clock, n = 1** | **SHUT** | **SHUT** |
| All powers n from 0.5 to 3 | SHUT, FRAGILE, **carried by the pairs** | SHUT, **carried by the pairs** |

## Numbers

X is the root of the summed squares. The frozen line is X = 5. X is not a plain number of errors: with two degrees of freedom (three data sets, one shared number) n = 1 stands at 6.3 / 6.9 errors, with three at 6.0 / 6.7.

| X | n = 0.5 | 0.75 | **1** | 1.25 | 1.5 | 2 | 3 |
|---|---|---|---|---|---|---|---|
| canonical, main | 8.85 | 7.68 | **6.61** | 6.02 | 5.79 | 6.08 | 6.05 |
| canonical, blind | 9.50 | 7.79 | **6.64** | 6.05 | 5.81 | 6.10 | 5.97 |
| alt, main | 8.98 | 8.19 | **7.23** | 6.54 | 6.20 | 6.29 | 6.39 |
| alt, blind | 9.76 | 8.31 | **7.25** | 6.56 | 6.23 | 6.31 | 6.37 |

The best stiffness for n = 1 is 4.2 / 3.7 per Mpc. There clusters, heavy galaxies and pairs give 17, 13 and 14 squared errors (alt 20, 16, 17). The reviewer's own cluster count gives the same 6.61 / 7.23.

## What it hangs on

**No single change brings n = 1 below the line.** The smallest values of X:

| change | canonical | alt |
|---|---|---|
| core of the clusters taken at 50, 150, 200 kpc in place of 100 (reviewer; **left off the frozen list, though it was known to matter**) | 6.32, 5.93, **5.48** | 6.55, 6.50, 6.03 |
| core mass 20 per cent lower | 5.90 | 6.38 |
| common cluster error 0.3 or 0.4 in place of the **assumed** 0.2 | 5.8, 5.4 | 6.4, 6.0 |
| depth of the galaxies counted from the halo's edge, as in the clusters (reviewer; the frozen page counts it from far away) | 5.82 | 6.28 |
| second program for the galaxies' curves (OPR6B) | 6.58 | 7.22 |
| one whole row left out: clusters, galaxies, pairs | 4.8, 4.3, 5.5 | 5.3, 4.2, 5.9 |
| lone pairs weighed by the fresh sky alone (1.20 +- 0.23), or with no word on their weight at all (`ofc2_weight.out`) | 5.92, 5.95 | 6.45, 6.41 |

**Several weaknesses together do.** Common error 0.3 with both other rows weakened by a quarter: 4.98 / 5.45. With the core mass 20 per cent lower on top: 4.51 / 4.93.

- **What pushes when two galaxies fall together is an assumption.** The pairs' row lets all of a pair's measured weight push. For a related clock KWH1 (7bcd1aec38) finds that the pairs' objection falls from 3.4 / 4.1 to 1.9 / 2.2 errors if only each galaxy's own resting halo pushes and the rest falls freely. OPR10 has since shown that in this equation it cannot: loose cold dark energy pushes too (one program, streams that cross not covered). So the row stands as counted.
- **The pairs' floor was tested and stands** (KTP1, 07ceb84f9f, FLOOR STANDS on both footings, both programs), so the row is not redone. KTP1 voted only on 0 to 2 per Mpc; the best places here, 4.2 / 3.7, lie above that. The floor hangs on the lensing weight of the pairs, and the fresh sky's weight alone would lift it; the word here for n = 1 does not change with it (table above). KTP1 also warns that its raw scores are chi-squares of four numbers; the row here takes off the same count without any push, so that does not touch it.
- **For n of 1.5 and more the pairs carry nearly everything.** Without them X is 2.9, 1.7 and 0.8 at n = 1.5, 2, 3. So "no power works" is the pairs' old result, not a new one. A clock with n = 3 fits clusters and heavy galaxies together, and in the Bullet's scene its halo gets through in one case (CXC2); only the pairs shut it. With the fresh sky's weight they would only strain it (4.6 / 4.8), but a weight twice as exact would shut it again at any middle up to 1.2 (5.6 to 8.1; 4.7 / 5.2 at 1.3, `ofc2_weight.out`).
- The order was broken once: the commit of the main programs failed on the shared lock and the count ran before it was repeated. By file times nothing changed in between, and the blind program does not depend on it.

## What it means

**A clock with n = 1 that stands still, is equally stiff everywhere, and has been soft since about redshift 0.5, does not fit the three kinds of data together.** That is the window which the closing rule calls A1. This test was designed after others had reported, so by that rule it does not vote on the closing page's first line. It votes on the second, which waits for Carl's decision.

**Not covered:** a clock that turned soft only lately; a stiffness that depends on the place or on the pull; other functions than powers; a clock that is falling in or stirred; streams that cross. The halo's edge is put in by hand in every row. **Form B as adopted is not touched:** its halos are put in by rule.

Termination line: OFC2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
