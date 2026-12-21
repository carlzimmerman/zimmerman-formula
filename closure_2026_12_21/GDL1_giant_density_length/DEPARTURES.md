# GDL1 DEPARTURES
- D1. The first data run printed "3 KPC FITS". That was a coding slip: it used half the two-sided error (0.42) where the criteria say the error on the side facing 3 (0.54, above the 0.5 limit). The word by the frozen text is UNDECIDED.
  No number changed.
- D2. KA3 is read as the difference from the mock's true slope, because the mock's flare gives each slab a slope of its own. The frozen text said abs(1/h) < 0.03; both readings pass.
- D3. The mocks' "known h" is the true slab-averaged slope of the mock (equal to the input h within 0.3 %).
- D4. `gdl1_fetch.py` and `gdl1_prep.py` measure completeness only. The fetch ran before the criteria were committed, as the criteria say.
- D5. `gdl1_posthoc.py` (motions alone, both tracers, height, column, re-scoring) was written after the results were read and carries no word.
- D6. V2's errors are statistical. V1's systematic for h uses the full frozen error.
- D7. The mock luminosity function comes from giants 2 to 4.5 kpc away and is assumed the same farther out.
