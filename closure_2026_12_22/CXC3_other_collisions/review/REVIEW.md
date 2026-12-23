**SOUND WITH CHANGES.** W1 WINDOW and W2 SHUT, FRAGILE follow from the page's rule, and "no weight" is right. But "7 to 13 errors" and "what lets the clock through is speed" say too much, and RESULT.md leaves out a mark its own grade prints.

Own programs on the stored runs, no new collisions: `review_average.py`, `review_count.py`, `review_rows.py`, with `.out` files.

## Recomputed

| | lane | review |
|---|---|---|
| W1, X for 12 halves; both sides counted | 1.2; 5.7 | 1.23; 5.72 |
| Halos that pass | 2.3 | 2.35 |
| 400 made-up tables: clock excluded | 0 | 0 (largest X 10.6, line at 30.1) |
| Average, starts x1 and x1.5, R 0.3 to 1.0 | 0.87 0.89 0.85 0.46 0.54 | 0.90 0.90 0.85 0.47 0.55 |
| The same, maps of 50 kpc | 0.54 0.33 0.26 0.24 0.29 | 0.57 0.34 0.27 0.25 0.30 |
| One size, starts up to 2.2, errors | 3.9 3.6 3.6 3.0 3.0 | the same |

## Faults

**1. The count: the claim holds.** The made-up test is fair. Plainer proof: put every lens peak exactly on its galaxies (the worst case for the clock) and keep the seen gas lags: X is 2.2.

**2. The average: the direction holds, "7 to 13 errors" does not** (RESULT.md line 23). A slope is the right form for equal errors; D7 was committed before the output; time, ring and turn-around weights are reasonable. But:
- Only the published error is counted. In made-up surveys (72 pieces, 60 kpc error on each offset) the clock's slope scatters by 0.09 to 0.15 (that noise included), more than 0.07.
- At 50 kpc the lane's own numbers are 4.0 to 8.3 errors. There 2 to 64 per cent of made-up surveys pass the corrected limit of 0.29.
- The choice of pieces can reach the published range: light halves (1.2 against 5.7) at 50 kpc give 0.05 to 0.13 for R 0.4 to 1.0, 1.3 to 2.4 errors.
- Two things point the other way. Gas lags over 300 kpc carry 63 to 95 per cent of the weight; below 300 the clock gives 0.77 to 1.16 (but passing halos 0.46 to 0.53). And in the blind program's looks (start x1) the low values at 50 kpc (0.43, 0.32, 0.25) come from peaks made by the galaxies' own assumed mass; without them 1.00, 0.91, 0.92.

**3. One size, starts up to 2.2** (line 24). At 50 kpc 2.5 to 3.8 errors; without the Musket Ball (second-hand numbers) 2.2 to 3.2. If halos simply pass, 17 per cent of made-up tables put even the kindest size over 3 errors; if the clock is true, none of 750 do. So it leans against the clock, no more.

**4. Speed** (line 25). With starts up to 1.5 the page's count still reads X 8.2, WINDOW. Only at x1 is it 39.7 (3.9 errors), and there passing halos do worse (65.9).

**5. W2** (line 17). "The Bullet alone already reads 5.9" spreads its 72.5 over 16 numbers. With its own four it reads 7.8; the other halves dilute it. W2 carries nothing from the eight clusters.

**6. A mark left out.** `cxc3_grade.out` line 56 prints "W1 WINDOW, FRAGILE": four rows read SHUT with X 2.7e10, because `cxc3_grid.py` lines 83 to 84 grade unfinished rows in which three clusters have no scene. The 12 finished runs, graded at their own clusters, give 0.0 to 1.0: no change.

**7. Data.** RESULT.md has no table of offsets; I checked `cxc3_data.json` against DATA_REREAD.md. It agrees, except: Abell 2034 S is -173 though its side is only inferred, so amendment A1's rule 2 asks for +173 (W1 stays 1.23; one size becomes 2.6 to 3.5 errors). CIZA J0107's 160 kpc is lens peak to gas; galaxies to gas was not found. The Musket Ball's gas lags are added up. And 296 collisions were graded, not 300.

## Sentences for RESULT.md

1. *Answer:* "Even if every lens peak sat exactly on its galaxies, the clock's misfit would be only 2.2 for 12 halves. With these gas lags and errors no lens peak could have excluded it."
2. *W2:* "The Bullet alone, with its own four numbers, reads 7.8 errors; the other twelve halves only dilute it to 6.0."
3. *Point 1:* "In ordinary falls the clock gives 0.46 to 0.89 with maps of 100 kpc and 0.24 to 0.54 with maps of 50. That is 4 to 13 times the published error, but not a significance: made-up surveys of the clock scatter by 0.09 to 0.15, and light halves alone can give 0.05 to 0.13. It leans against the clock; it does not exclude it."
4. *Point 2, add:* "With maps of 50 kpc 2.5 to 3.8; without the Musket Ball 2.2 to 3.2."
5. *Point 3, replace:* "The kindest runs are fast, but speed is not needed: with starts of at most 1.5 times free fall the count still reads WINDOW (8.2)."
6. *Rows:* "The grade prints W1 as FRAGILE only because it graded four unfinished rows. The 12 finished runs change nothing at their own clusters."
7. *Question:* "296 of 300 collisions"; "published or added-up places".

## Not checked

The fluid program, finer cells, other lines of sight, the papers themselves, the gas lags and lensing resolution of the published sample.

CXC3 review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
