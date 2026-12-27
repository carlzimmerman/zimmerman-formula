# WBM30, second program: do the too fast pairs bend?

Written 2026-12-27 from FROZEN_CRITERIA.md, blind to the first program. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED; the footings are never pooled (A1's odds here are those of the canonical footing).

## Verdict

**Fast pairs: THEY BEND AS A1 ASKS, FRAGILE.** That is the word by the letter of section 6, and it is met by a hair: psi = 1 is worse than the best by 1.8, the line is 2. What is firm is the other half: the fast pairs do bend (ln L over "none" 12.3). How many of them do is not: **psi = 0.65 +- 0.28**, so half of them is as good as all.

**Slow pairs: THEY BEND AS A1 ASKS, FRAGILE**, phi = 1.2 +- 2.1. This number is of little use: it moves from 0.5 to 4.7 with the rule for RUWE.

| | best | error of the fit | half range of the * rows | together | ln L over 0 | ln L over 1 |
|---|---|---|---|---|---|---|
| psi fast (108 pairs) | 0.65 | 0.19 | 0.21 | **0.28** | 12.3 | 1.8 |
| psi middle (581) | 0.69 | 0.13 | 0.23 | **0.26** | 28.0 | 2.7 |
| phi slow (18,405) | 1.21 | 0.37 | 2.09 | **2.12** | 25.3 | 0.2 |

In my weights A1 asks for 1.00 of the fast pairs and 0.76 of the middle ones (the page says 0.69).

## Order of work

Programs finished, C1 met, fingerprints written (`s2_before_opening.out`), then the locked file opened. The two programs were not changed after that. `s2_after.py` was written after the reading and has no vote.

## Checks

| check | result |
|---|---|
| Own orbits against WBM20's | agree within a few per cent up to 10 au and within some 15 per cent beyond, in false motion, change and leftover |
| C1, 8 skies each | MET. phi 0, 0.5, 1 come back as 0.04, 0.41, 0.81. psi fast 0.04, 0.61, 0.97 (all 24 skies: 0.05, 0.58, 0.96). psi middle 0.01, 0.47, 0.93 |
| C2 | MET. Over 2, 3, 4 scaled errors: 3,259, 577, 112 seen; 3,225, 622, 128 made-up; middle 68 per cent the same |
| C3 | MET. phi near 1.27 +- 0.57, far 1.08 +- 0.46. psi fast 0.66 +- 0.24 and 0.61 +- 0.30. psi middle 0.36 +- 0.20 and 0.83 +- 0.16 (1.8 errors) |
| C4 | MET. Slow twins given to the fast pairs: psi 0.04 +- 0.10; phi gives such slow pairs a share of 0.17 (1.2 errors) |

## Count without a model of hidden stars

Changes in units of the error as fitted on the slow pairs. Twins: the 40 slow pairs most alike in both magnitudes, distance and RUWE.

| | pairs | over 2 errors | over 3 errors |
|---|---|---|---|
| fast | 108 | 29.6 +- 5.2 % (32) | 11.1 +- 3.2 % (12) |
| their slow twins | | 16.7 +- 0.7 % | 2.5 +- 0.3 % |
| middle | 581 | 24.8 +- 2.1 % (144) | 6.7 +- 1.1 % (39) |
| their slow twins | | 18.0 +- 0.4 % | 3.3 +- 0.2 % |
| slow | 18,405 | 17.7 +- 0.3 % | 3.1 +- 0.1 % |

The model foretells for the fast pairs 16.9 and 3.0 per cent with none hidden, 25.0 and 8.8 with half, 33.7 and 13.7 with all. The count lies between half and all.

## Rows

Best value +- error of the fit (ln L over 0, over 1). * counts in the error.

| row | phi slow | psi fast | psi middle | word, fast |
|---|---|---|---|---|
| main | 1.21 +- 0.37 (25.3, 0.2) | 0.65 +- 0.19 (12.3, 1.8) | 0.69 +- 0.13 (28.0, 2.7) | AS A1 ASKS |
| * three zones | 1.20 +- 0.35 (25.7, 0.2) | 0.68 +- 0.20 (12.7, 1.4) | 0.67 +- 0.13 (27.7, 3.0) | same |
| * heavy | 0.95 +- 0.25 (22.2, 0.0) | 0.68 +- 0.20 (12.7, 1.3) | 0.56 +- 0.11 (24.4, 6.7) | same |
| * few | 0.84 +- 0.31 (19.1, 0.1) | 0.73 +- 0.22 (11.5, 0.8) | 0.99 +- 0.18 (27.2, 0.0) | same |
| * many | 1.34 +- 0.37 (27.9, 0.5) | 0.62 +- 0.18 (12.5, 2.3) | 0.59 +- 0.11 (28.2, 5.8) | CANNOT TELL |
| * RUWE climbs less | 0.55 +- 0.16 (18.1, 2.5) | 0.55 +- 0.17 (10.7, 3.2) | 0.53 +- 0.11 (23.1, 7.0) | CANNOT TELL |
| * RUWE climbs more | 4.70 +- 1.82 (34.1, 7.6) | 0.80 +- 0.21 (13.7, 0.5) | 0.92 +- 0.14 (34.7, 0.2) | same |
| * no weight by RUWE | 3.34 +- 0.86 (34.9, 8.2) | 0.96 +- 0.26 (13.0, 0.0) | 0.92 +- 0.16 (34.8, 0.1) | same |
| * two bell curves | 1.33 +- 0.39 (32.0, 0.4) | 0.65 +- 0.19 (12.2, 1.8) | 0.70 +- 0.13 (30.2, 2.5) | same |
| * stars one by one | 0.52 +- 0.16 (25.6, 2.8) | 0.71 +- 0.16 (22.7, 1.9) | 0.60 +- 0.12 (30.7, 5.2) | same |
| near | 1.27 +- 0.57 (12.0, 0.1) | 0.66 +- 0.24 (9.8, 1.0) | 0.36 +- 0.20 (3.4, 3.6) | same |
| far | 1.08 +- 0.46 (11.6, 0.0) | 0.61 +- 0.30 (2.6, 0.8) | 0.83 +- 0.16 (25.9, 0.6) | CANNOT TELL |
| fast from 1.9 (46 pairs) | as main | 0.95 +- 0.22 (13.4, 0.0) | as main | same |
| fast from 1.5 (232) | as main | 0.78 +- 0.15 (26.6, 1.1) | 0.56 +- 0.15 (14.2, 3.9) | same |
| RUWE under 1.05 | 15.8, end of the scale | 1.00 +- 0.23 (6.8, 0.0) | 1.00 +- 0.07 (38.0, 0.0) | same |
| over 10 arcsec | 1.06 +- 0.36 (21.3, 0.0) | 0.66 +- 0.21 (11.6, 1.3) | 0.55 +- 0.15 (13.7, 3.7) | same |
| none over 5 stated errors | 0.01 +- 0.07 (0.0, 20.7) | 0.52 +- 0.20 (5.0, 2.9) | 0.37 +- 0.13 (6.4, 9.5) | CANNOT TELL |
| mine: RUWE also lowers the number | 0.46 +- 0.18 (13.4, 2.3) | 0.63 +- 0.19 (11.3, 1.9) | 0.66 +- 0.13 (24.6, 3.2) | same |

The word for the slow pairs changes to CANNOT TELL in "RUWE climbs less" and "one by one", and to MORE in "RUWE climbs more" and "no weight by RUWE".

**Which orbits**, if the fast pairs hid only these: within 10 au 0.24 +- 0.08 (11.2, 43.2); 10 to 40 au 0.61 +- 0.17 (12.7, 2.6); over 40 au 1.00 +- 0.21 (3.1, 0.0). So 10 to 40 au fits best. All of them within 10 au is ruled out; all of them over 40 au bends too little.

## Afterwards, no vote

- Companions drawn afresh: psi fast 0.67 (13.2, 1.5), psi middle 0.70, phi 1.30. The draw does not matter.
- **A few pairs carry it.** Without the two that speak most for a bend, psi fast is 0.51 (4.2, 2.8); without the five, 0.29 (1.0, 4.8). Taking out the best ones lowers any true signal too, so this shows how few they are, not that they are wrong.
- **By speed:** 1.7 to 1.9 (62 pairs) psi 0.19 +- 0.19 (1.4, 4.2); 1.9 to 2.2 (42 pairs) 0.92 +- 0.23 (12.4, 0.1). The pairs just past the line hardly bend. A1 asks for all of them too.

## What differs from the page

- RUWE moves the weight between companions but keeps A1's number, because A1 already fitted its number by class of RUWE. The page does not say which. The last row does it the other way.
- The error's scale is fitted in five steps cut at G 13.3, 14.8, 15.8 and 16.5 of the fainter star.
- C4 hands over the slow pair's change in units of its error, not in mas/yr.
- "None over 5 errors" uses the stated error, not the scaled one.
- My first library of companions had a fault in the orbit solver, seen in the comparison with WBM20's. It was mended and made anew before any made-up sky was read.
- psi cannot pass 1. Where the best is at 1, the error is the lower side alone.

## What I distrust

1. **The word hangs on 0.2 in ln L** and on how RUWE climbs. "psi = 1 not excluded" is all it says. "Some bend, perhaps all" is the fairer sentence.
2. **phi.** It comes from slow pairs whose change is over 5 errors: without those 164 pairs it is 0. That row cuts away real companions as well, but wings of the error would look the same. My own programs also give phi back 0.09 to 0.19 too low.
3. **Bad measurements.** A pair with a poor motion would be both fast and changed. The twins speak against a trait of such stars, not against single bad cases among 108 pairs.
4. The population's share left (0.25) was set partly by changes over 3 errors, so the slow pairs are not a wholly new test of it.

## Files

`s2_model.py` (orbits, weights, likelihood), `s2_run.py` (made-up skies, rows, checks, words), `s2_after.py`; outputs `s2_*.out`; `s2_lib.sh` makes the companions. Large tables in `_external_data/wbm30_second/`.
