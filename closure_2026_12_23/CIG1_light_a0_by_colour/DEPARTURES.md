# CIG1 departures and choices of the first program

FROZEN_CRITERIA.md with AMENDMENT_A1.md. Written before any CIGALE mass was on disk.

**Departures**
- P1. Stand-in run: the light is made up too (model on the stand-in masses, the lenses' own cross shear as noise). Stand-in masses under the real light would have given away the old-mass a0, which only the final run may print.
- P2. Check (c): this program's first line was one error of our own, and 2 of the 4 joined numbers met it (red lies 1.4 and 1.9 errors high). **It was then changed after that was seen**, first to the stored fit's own error range (`cig1_stored.py` repeats WFI7's fit, which had stored no error), then to the 2 errors of amendment A1, 9. Both counts are printed. The two fits weigh the classes differently: WFI7 joins three class amplitudes with an allowance per class, the criteria ask for one mean over all lenses, where heavy galaxies count more.
- P3. Check (e), 0.3 dex off: up is called OFF, down is not. Printed as FAIL and left so (amendment A1).

**What amendment A1 changed in this program**
- Point 1: the order was already this one; the other order is added as a row that is not counted.
- Point 7: the median offset had been taken from galaxies at z 0.03 to 0.37 only; now from all matched ones with DESI's own redshift.
- Point 8: the row's name now says that it only takes lenses away.
- Point 9: line of check (c), see P2. Point 10: chi-square must rise by more than 1 (it had been: rise at all).
- Points 2, 3, 4, 5, 6, 11: already so.

**Choices neither page settles**
- C1. WMAP7 = H0 70.4, matter 0.272.
- C2. Shape chi-square: ring errors from the cross shear, rings taken as independent, as in WFI7.
- C3. Lenses whose redshift is not DESI's own (1,852 KiDS, 1,746 DECADE) stay in the count of (d), though they can hardly have a CIGALE mass.
- C4. a0 is sought between 1e-13 and 1e-7; redraws that run to an end are counted in the output.
- C5. Masses at random: handed out within each sky, over both colours, mean of 5 draws; each colour must meet the line.
