# PGL1: departures from the frozen criteria (7a7aa841e3)

1. The pair energies per grain in T2 are the textbook values for the three cubic lattices in a smooth background; they were not computed again here.
2. The slope of (1 + z)^2 is taken at A0ZB3's middle redshift (0.86). A0ZB3 fits its own reference slopes over the 85 galaxies' redshifts.
3. A0ZB5's systematic error (0.255 dex per unit z, same sample) is printed beside the frozen comparison. The criteria did not ask for it. It weakens the exclusion from 3.2 to 2.1 errors.
4. With the pair energy taken off, one branch almost cancels it (kappa 7.6). That case is in the frozen menu and stays in the printed range; the ranges without pair energy are printed beside it.
5. The remark on grains of both signs of mass is an argument in words, not a calculation.

## After the audit (`audit/AUDIT.md`: CONFIRMED WITH CORRECTIONS)

6. **The class** (1, 2). The draft said a neighbour's pull can be a0 "only if" two postulates are added. That was too strong: q <= 1 was left out, and open lattices, random grains and bound pairs escape. And the two postulates are not enough. RESULT.md and the Lean header now say so.
7. **Grains of both signs of mass** (3): the draft's reason was wrong; the remark is gone.
8. **T7** (4): 0.24 and 0.31 of Newton's pull hold for two points, not for the foils of the experiment. The table now quotes the audit's comparison with the torque runs.
9. **T5** (5), **"why one"** (6), **the 1.5 line, "happens to be"** (9): wording corrected. A0ZB3's own grade of its data is now quoted (8).
10. **Added after the audit, not seen by it:** the Lean theorems `tail_in_heat`, `horizon_number`, `heat_needs_time` and `pgl1_after.py`. They carry no frozen word.
