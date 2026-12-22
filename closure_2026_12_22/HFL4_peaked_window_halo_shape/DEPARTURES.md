# HFL4: departures from the frozen criteria, and what went wrong on the way

1. **The solver was changed after the first prediction.** First run (programs of 814cc672e6): in 43 of 304 tables the shape signal changed sign, reached more than 0.4 of the round signal or jumped by more than a factor 1.6 between neighbouring points beyond 3 r_M. They were those with axis ratio 0.25, with the steepest light
   (Sersic 2.5) and with the outer light 1.5 times flatter. Upper edges came out at 3.5 to 16 for m = 4 with the measured outer light, at 0.1 to 5.5 for m = 3 and up to hundreds of thousands for m = 4 with an outer light as flat as the body.
   Cause: the smoothed density was built from its first five even multipoles only. For small windows near very flat light that cut series goes below zero, and c, which divides by the density, runs away. In truth c is never above 1 for a density that is positive everywhere.
   Repair: nine multipoles (l up to 16); c capped at 1; the weight set to zero for windows more than five times smaller than their distance from the centre, where c is small (for smooth round light of order (window/distance)^2, for a flat body (window/thickness)^2).
   Test (`hfl4_probe.out`), against l up to 24 and a limit of twelve times, at 4, 12, 26 and 70 r_M: no change above 0.3 per cent for axis ratio 0.4, also with Sersic 2.5 or the outer light 1.5 times flatter; for axis ratio 0.25 up to 5 per cent (m = 3) and 11 per cent (m = 4). That shape has little weight, and the gaps are 7 errors.
   After the repair none of the 304 tables is caught by the same three tests; all known-answer checks were run again and pass; both mutations fail. At 3 to 70 r_M, 96 of the 304 shape signals changed by more than 0.2 per cent and 77 by more than 1.
   The values for all red galaxies at the middle inputs are the same to three decimals before and after. **The words of m = 4 changed from WITHIN THE BRACKETS to SHORT** (all red and the two lighter columns, both footings); the words of m = 3, the headline, did not.
2. The first version of `hfl4_tables.py` stopped with an error before writing anything (it could not hand its jobs to other processes). Fixed before the first run.
3. K4 for m = 3 passes with little room: 0.96 per cent against a line of 1.
4. `hfl4_rest.py` was written after the numbers were known and decides nothing.
5. The comparison with the outer light as flat as the body was printed for information; the criteria do not ask for it.
6. **The first explanation of the rounding was wrong** and was replaced after the review (`REVIEW_1.md`, `hfl4_probe.py`). An option for that probe was added to the solver afterwards; without it the solver gives the same tables as before.
