# WBM6 departures from the frozen rules

1. **How the share of hidden stars is counted (changed after check K2 failed, before any real speed was read).** The frozen formula takes the slow twins as free of hidden stars. They are not. With the mix planted at a share of 1.03 / 1.05 (near / far) of the
   excess it read 0.82 / 0.90, outside the line of 0.15. Now the twins hold hidden stars in step with the fast pairs, as in the made-up skies, and b (signs without hidden stars) and h (fast pairs with one) are solved together. K2 then reads 0.91 / 0.96 for the mix and
   0.95 / 1.05 for the slow kind, and passes. It still reads low by up to 0.12 for the mix.
2. **Numbers the rules left open, fixed in the programs before the real pairs were read:** radial speeds "differ" at 3 km/s and 3 errors; excess noise above 0.1 mas; off the main sequence at 1.5 mag; motion changed at chi2 > 11.83 in part A (6.18 in the cut of part B, as
   frozen); 48 made-up skies in part A; tails of a Student law with nu = 9.8 / 9.6; the error of D holds the systematic error once.
3. **`wbm6_after.py` was written after part A's numbers were seen.** It has no vote.
4. **Excess E.** With WBM3's orbit sizes orbits and noise make 30 near and 59 far fast pairs, not the 34 and 65 of PAO2 (older sizes); the law makes 77 / 89 near, not 94 / 106.
5. **Two signs could not work here.** The catalogue builder already removes pairs whose radial speeds differ, so that test sees nothing by construction. Gaia's lists of doubles on disk cover the near sample only (20 far pairs are in them).
6. **Numbers of made-up skies.** Part B: the frozen 64 for every case, gravity and sample; none is short. Part A 48, check K2 12, check K3 24: the rules gave no number for these.
7. **The comparison of the halves uses a sample that has no vote.** The far dirty pairs have a speed scale of 1.08, outside the 0.95 to 1.05 a vote needs. The rules did not say what the comparison does then; the program, written before the reading, uses both
   samples. Near alone is given beside it in `RESULT.md`. The word is the same.
8. **"Unexplained" cannot be given as the rules ask.** With the frozen formula hidden stars of the mix ask for more than the whole excess, so what is left is negative (-0.32 +- 0.13 near, -0.40 +- 0.09 far). That says the made-up hidden stars are not the real
   kind; it is not a measurement. `RESULT.md` gives the floor that needs no model instead, and says it was added afterwards.
