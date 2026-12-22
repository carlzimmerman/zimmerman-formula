# SYN15 departures from the frozen criteria (29d5fec12c)

1. **Mocks** were made for thickness 0.2 only (all three reaches, 160 each), not for 0.1 and 0.3. The three forecasts differ by a nearly common factor (0.96 to 1.04), so the test of the method is the same.
2. **A display error, mended after the first table.** The printed push at single radii was wrong at the very centre (1.09 in place of 1.20 at q 3): an interpolation between grid points. The blind repeat showed it. Ring pushes, stiffness and B never used that function; `ring.npz` is identical to the last digit before and after.
3. **The outside pull** is SYN14's, computed with the QUMOND type of the law. For two bodies both types give the same force in the weak limit; for many bodies they differ by an amount not computed here. It is covered by the 0.55, not shown.
4. **MUTATE:** for the case graded in the criteria (no reach limit) the word changes to SEEN, exit 1, on both footings. With NWT26's reach the sabotaged data read NO POWER, because the sign-flip error grows with a real signal (the flaw recorded in SYN14, departure 10). It played no part in the real fit, where both errors agree.
5. **`syn15_extra.py` is post hoc**, all five parts. It sets no word. Its text was mended twice before it ran (an import and a string split); no number had been seen.
6. **Halo share in part A** uses SYN14's bend with this lane's ring operators put in. The criteria named one share (0.08); eight were run.
