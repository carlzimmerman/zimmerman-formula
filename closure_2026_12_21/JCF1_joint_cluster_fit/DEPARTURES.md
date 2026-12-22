# JCF1 departures and notes

- **N1. KiDS rows enter linearly,** (data - prediction) / prediction / ln 10, so that each row's own score equals the card's. Entered as logarithms, the worst p is 0.186 instead of 0.173.
- **N2. The gas centre on the eRASS1 rows is -0.022, not -0.017.** KiDS's and HSC's predictions already carry gas x 10^0.005 (`esh1_grade.py` line 69 and the card's base); eFEDS's do not. The physical centre is the frozen one.
- **N3. Record's outskirts at all four cells** come from SBC1's store. GLC3 holds them at one cell only, where the two are equal.
- **N4. "Record's gas beyond R500" keeps the error term** for that gas; "all input errors halved" halves the shear scales too.
- **D1. The rival's rows were moved to form B's two values of h.** The stored eFEDS and SPT rows, and my first run of HSC and KiDS, sat at h 0.7. I changed this after seeing the first run (HSC +0.091 / +0.102, eFEDS +0.20 / +0.29). The change **helps** the rival.
- **D2. Two distance frames for the rival.** CAG2's stored rows use this framework's distances, about 3 % larger than standard cosmology's own. Both are printed; the words agree.
- **D3. The rival's own responses to gas and stars** are used (computed for HSC, KiDS and eFEDS; -1 / (1 + f*) for the mass rows) instead of form B's -1.15.
- **D4. First pass stopped** at the cells where GLC3 has no stored row (see N3). The one finished cell read p 0.17, as now. No rule was changed after it.
- **D5. Added after the fact, marked so in the output:** the pulls, the survey-against-pointed contrast, the table of what would decide, the logarithm check, the own-R500 variant of the rival, KA3.
- **D6. The frozen gas scale was not the best one on record.** The criteria took GDC1's (-0.017 +- 0.032, 9 clusters); GS4 (`rebuild_2026_10_22/GS4_pointed_gas_offset`) had +0.005 +- 0.017 from 45. The graded word keeps the frozen value; GS4's is in
  `jcf1_after.py`. It lowers p from 0.17 to 0.13 and changes no word.
- **D7. Added after the fact:** DES against KiDS from arXiv 2402.08456, read after the graded number was known.
