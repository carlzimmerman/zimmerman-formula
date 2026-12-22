# HFL4: departures from the frozen criteria, and what went wrong on the way

1. **The solver was changed after the first prediction.** First run (programs of 814cc672e6): 43 of 304 tables had a shape signal that changed sign or blew up, all for the flattest shapes (axis ratio 0.25) or the most extended light (Sersic 2.5, outer light 1.5 times flatter). The rows for the middle inputs were
   smooth; the upper edges of m = 4, and of both m with an outer light as flat as the body, came out in the thousands.
   Cause: the smoothed density was built from its first five even multipoles only. For small windows near very flat light that cut series goes below zero, and c, which divides by the density, runs away. In truth c is never above 1 for a density that is positive everywhere.
   Repair: nine multipoles (l up to 16); c capped at 1; the weight set to zero for windows more than five times smaller than their distance from the centre, where c is of order (window/distance)^2 and the weight its cube.
   Test: four of the worst galaxies with l up to 8, 16 and 24, with that limit at 5, 8 and 12 and with a finer grid. With l up to 16 or 24, all of these agree within 2 per cent at 3 to 12 r_M.
   After the repair no table of the 304 is suspicious, all known-answer checks were run again and pass, both mutations fail, and tables that were sound before changed by at most 0.2 per cent. **All middle values for all red galaxies are the same to three decimals before and after.**
2. The first version of `hfl4_tables.py` stopped with an error before writing anything (it could not hand its jobs to other processes). Fixed before the first run.
3. K4 for m = 3 passes with little room: 0.96 per cent against a line of 1.
4. `hfl4_rest.py` was written after the numbers were known and decides nothing.
5. The comparison with the outer light as flat as the body was printed for information; the criteria do not ask for it.
