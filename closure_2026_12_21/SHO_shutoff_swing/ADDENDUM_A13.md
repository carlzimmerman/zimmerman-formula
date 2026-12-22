# SHO addendum A13 (2026-12-21): what the kept-back half has to say (SHO39)

Committed alone, before any speed of set B or X is fitted in part 2 or with the split by viewing angle. It adds to A12 what set A showed, as hypotheses to be tested once. A12 stays in force.

## What set A showed (57 galaxies, found while looking, so not evidence yet)
Size A of the action's disc effect on top of the round relation (0 = round relation, 1 = the action's true disc field). In the prediction: a gas layer in vertical balance and random gas motion, both for 10 km/s, at fixed size (`s39_ord.py`, `s39_gas.py`); ripple factor q, a0 and the nuisances free. Eleven galaxies whose published curves already contain the random-motion correction (from the papers, `D1_data_red_team/DRIFT_TABLE.tsv`) do not get that term.

| sample | A on set A | galaxies with their own size |
|---|---|---|
| clean: beyond two disc lengths, and inside for discs seen at up to 65 degrees | -0.23 +- 0.30 | -0.00 +- 0.25 |
| beyond two disc lengths | -0.93 +- 0.26 | -0.93 +- 0.25 |
| inside, seen at up to 65 degrees | +0.26 +- 0.46 | +0.50 +- 0.35 |
| inside, seen at more than 65 degrees | +1.87 +- 0.37 | +1.84 +- 0.46 |

- Reading proposed on set A: the sign that discs act like the action's field inside two lengths comes from discs seen nearly edge-on, where dust and blending along the line of sight slow the measured inner speeds. No law of gravity depends on our viewing angle.
- In clean discs the leftover from the round relation is one dip of 15 +- 4 per cent in speed near half a disc length; from 0.8 to 11 lengths it stays within 2.2 per cent (`s39_dip_A.out`).
- 24 simulated copies of set A: a true round relation gives the action -47 in -2 ln L (-63 to -37), a true action's field +42 (+18 to +70). The real set A gives -63.
- Search: 275 equations and descriptions scored (993 rows, `parts/trials_*.tsv`), and 115 templates in W2. No equation that counts under A12 passes on set A. Gains in -2 ln L overstate: for A in the clean sample the scatter between galaxies is four times what the curvature says (W2), so gains are also quoted in errors, from the scatter of the galaxies' own gains.
- Data side (lane D1): with every ordinary effect at its published size a true action's field would read about +0.75 in the clean sample and +0.60 beyond two lengths. The outer lean is soft: with those effects taken out of the real curves it is -0.4 to -0.7. One galaxy, UGC00731, gives 25 of the 63 points, and neither law fits it; without it the clean size is +0.01 +- 0.24, and inside two lengths alone the two laws are level.

## Hypotheses, tested on set B once, with the scripts as committed before this file (`s39_open.sh` runs them all)
| test | script | confirmed if, on set B alone | and on A and B together |
|---|---|---|---|
| H1 viewing angle: inside two lengths, A above 65 degrees minus A up to 65 degrees | `s39_final.py` | positive by at least 2 errors (errors added in square) | positive by at least 3 errors |
| H2 clean discs are round-like | `s39_final.py` | A(clean) within 2 errors of 0 and at least 2 errors below 1 | at least 3 errors below 1 and within 2 of 0 |
| H3 the outer lean | `s39_final.py` | A(beyond) below 0 by at least 2 errors | below 0 by at least 3 errors |
| H4 the dip | `s39_dip.py` | leftover at 0.5 lengths below 0 by at least 2 errors | below 0 by at least 3 errors |
| H5 the round relation holds outside | `s39_dip.py` | each node from 0.8 to 11 lengths is within 5 per cent of 0 or within 2 errors of 0, and none is 3 errors away | the same |

Each test is **CONFIRMED** (both columns), **NOT CONFIRMED** (first column fails), or **WEAK** (first holds, second fails). If H2 fails because A(clean) on B lies within 2 errors of 1 and more than 2 from 0, the word is **REVERSED**.
**H2 carries a tag:** SOLID if A(clean) on A and B together is also at least 3 errors below +0.75, the reading of a true action's field with every ordinary effect on; otherwise SOFT.
**H3, if confirmed, is not read as a law on the far side of the round relation:** ordinary effects can make about half of such a lean.
The word is taken with a0 free. It is **FRAGILE** if either footing's a0 changes it, or if, for H1 to H3, the second estimator (galaxies with their own size) changes the first column.
Also printed, deciding nothing: without the gas effects, without the three strongest pulls, with the gas pull free, with the line at 70 degrees instead of 65; and in `s39_beside.py` a second noise setting (.11, .99), mass-to-light gradients 0 and .055, sharp curves alone, beam-corrected curves alone, without CamB, and how many galaxies prefer each law.
Part 1 of A12 is run on B with nothing changed (`s39_part1.py`), and its words are taken as written there. Set X is reported beside and decides nothing.

## Finalists of part 2, constants frozen (`s39_cand.py`, dictionary FIN)
None of the three counts as an equation under A12, because none follows from an action. So the best word any of them can earn is FITS, NOT A THEORY; without it the word of part 2 is NOT FOUND.

| finalist | rule | constants | why it is here |
|---|---|---|---|
| round cloud | the extra mass inside a sphere is what the action's own field carries through that sphere, but spread evenly in direction | none | Carl's adopted round reading for the Milky Way's vertical rows (2026-12-21); on set A it gains beyond two lengths and loses inside |
| hollow round cloud | extra mass from the law on the baryons inside r, made round, its pull times R^2/(R^2 + c^2) | c = 0.5 disc lengths, FITTED on set A | the best description on set A. It uses the galaxy's own disc length |
| settling cloud | extra pull = w (action's) + (1 - w) (round cloud), w = 1/(1 + (t H0/0.02)^2), t = one orbit | 0.02, FITTED on set A | one constant and no disc length. On set A orbital time is not special: a fixed 2 kpc does as well |

**Data conditions (A12), all on set B:** gain of at least 9 in -2 ln L over the better of the round relation and the action's field in the clean sample; with the finalist in place, the leftover size of T within 2 errors of 0 in "clean inside" and in "beyond", in both estimators. Read with a0 free.
A finalist that meets them is **FITS, NOT A THEORY**; it is **FRAGILE** if a footing's a0 breaks them, or if its gain over the round relation without its three best galaxies is not positive, or if that gain is below 2 errors. Any other result is **NOT FOUND**.
Printed beside, deciding nothing: no mass-to-light gradient, without galaxies under 35 km/s, a second noise model, all discs together.

## What the words will and will not mean
H2 CONFIRMED means: SPARC's clean discs prefer the round relation over the true disc field of AQUAL-type theories with mu = x/(1+x), including the adopted action's. It is a statement about this sample, this mass modelling and this noise model. It does not touch lensing, clusters or the value of kappa.
It does not single out inertia-type laws, which the record closes by lensing; it says what a field equation would have to reproduce. The gas layer is held by a round vertical pull in all predictions, which slightly favours the action.
**No gate word moves whatever comes out.** Whether G10a should be regraded with the action's true disc field, and how the adopted action is read in discs, is Carl's to decide. kappa = 1/2 stays FITTED; footings are never pooled.
After the opening nothing new is fitted to set B in this lane: an idea that set B suggests is exploration and needs other data. A second person repeats H1 to H3 on set B with their own code (`D2_independent_repeat`).
