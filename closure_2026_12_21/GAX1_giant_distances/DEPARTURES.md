# GAX1 departures from the frozen criteria (c76b6f6ae3), and mistakes

**Before any speed with DR4 distances was read**
1. The criteria quote a real scatter of 0.023 mas for the spectral parallaxes (1.9 times the claimed one). The search list stopped at 0.024 and clipped two of the four values. Extended to 0.030 it reads 0.0246 mas (2.0 times).
   The final simulations use that value and the brightness offsets of the same run (`gax1_calib.json`).
2. The simulated "+2 / +23" and "+1 / +13" km/s in section 0 came from a design-stage run with hand-typed offsets and 0.018 mas. The final runs give +1.9 / +23.0 (spectral) and +0.7 / +13.0 (Gaia).
3. `gax1_density.py` crashed on one star with zero completeness in an extra slice (M_RP -1.5 to -1.0) that is not in the criteria. Such stars are now dropped. No frozen setup has any.
4. The simulation is split into two halves that run side by side (`main`, `side`). `formb.json` is form B's sealed curve as used in NCM1, written out once; KA1 would show any difference (it finds 0.0004 km/s).
5. T3 says "offset +- error" without naming the error. Settled before the run: the larger of the ten-sector jackknife and the formal error scaled to chi2 per degree of freedom >= 1.

**After the first real run**
6. The first version printed T1 as DISTANCE ERRORS ARE THE CAUSE. It ignored the frozen rule that T1b's word does not count when M2 misses its line. With the rule applied it is PART OF THE CAUSE. No number changed.
7. M1 was first scored with the zero point held at the corrected fit (+5.1 km/s, a pass). The criteria define the jump "after removing the fitted z", so the changed run must fit its own: +1.1 km/s, a **fail**. Both are printed.
   M1 and M2 say the same thing: a free zero point soaks up this kind of pattern, so T1b is a weak test.
8. The first run crashed after printing everything, while writing a true/false table to JSON. Fixed and rerun; same numbers.
9. The frozen text takes NCM1's loophole value as 1/h = 0.95 per kpc (h 1.05 kpc). That number is a sign slip of mine in NCM1's RESULT.md. T2's second word is reported as frozen but means nothing.
10. `gax1_extra.py` was written after the results were read, except part (a), which the criteria name. Its first version of (a) used the stars with speeds (68,971 stars, 1/h 0.625 +- 0.022). The one kept applies the same cuts to
    positions and brightness (69,195 stars, 0.627), so that it can be split by brightness and height. `gax1_azimuth.py` (the excess by direction) was also written after the results were read.

**Weak points of the frozen design**
11. T1a accepts any amplitude from 0.5. The data sit at 0.54 and 0.52, so the simulated error pattern is about twice too strong and the word is a near thing.
12. T3 lets the giants' thinning rate float inside T2's error. The fit then moves it by more than 3 sigma, to a rate the star counts exclude, and that is what lowers its excess.
13. T4's word on alt is decided by 0.04 km/s at two neighbouring ages.
