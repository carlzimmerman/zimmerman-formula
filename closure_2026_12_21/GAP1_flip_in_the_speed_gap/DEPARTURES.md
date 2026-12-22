# GAP1 departures (criteria 525055b1b5)

Written before any shear of these lenses was graded:
- D1. Part 3's spirals (super spirals, HI spirals) are left to another lane, SYN2, which opened on published fast spirals at the same time. Part 3 keeps only the list of switch speeds.
- D2. Averaging the two star masses leaves few lenses at the top: 18756, 10469, 4716, 931, 65, 4 per bin. A bin with fewer than 40 lenses cannot have a jackknife error over 40 patches: it reads CANNOT TELL.
- D3. The shear loop is written in C (KSY1's is Python) because one is not enough for 384,000 positions; KA1 compares them pair sum by pair sum.
- D4. Part 2 weights each pair of samples to the bin-wise smaller of their two mass histograms.
- D5. KA1 in the south (ADDENDUM_A1's sample) is checked on lenses whose 3 Mpc circle does not cross right ascension 0. KSY1's neighbour search does not wrap there and drops pairs for 463 of its 181,477 lenses; this lane's
  does wrap. Four of the first 300 southern lenses were such cases (difference up to 0.2 of the largest sum, always more pairs here); the other 296 agree to 2e-12. Found and fixed before any signal was read. KSY1's own words
  are not re-graded: 0.3 per cent of its lenses lose part of one side of their ring.

Written after the graded numbers were seen:
- D6. Part 1's word was corrected to the criteria's text (lowest bin, not lowest decided bin): canonical OFF ALREADY AT THE BOTTOM becomes NO VERDICT.
- D7. The "full" sample (`filled` option): blank MASS_MED values are replaced by MASS_BEST up to log 11.5, all centrals are used and three randoms per lens. Prompted by the blind check. Post hoc; sets no word.
- D8. The post hoc scripts (`gap1_posthoc.py`, `gap1_whydiffer.py`, `gap1_ladder.py`, `gap1_blank_masses.py`) set no word.
