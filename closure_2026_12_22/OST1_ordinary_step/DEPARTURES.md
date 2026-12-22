# OST1 departures from the frozen criteria

1. **A choice the rules do not mention decides the word.** While the star mass and level of a galaxy are fitted, `ost1.py` adds 4 per cent in squares to each speed error (SOFT). It was in the program committed before any real step was measured (72d2979451), but I did not write it into the rules, and only the repeat's disagreement showed that it matters.
   W1 to W3 in `ost1_why.py` were written after that. The rules' silence is my fault, so the lane's word carries NOT REPEATED AS WRITTEN.
2. The Milky Way's step differs between the runs (0.053 / 0.043 mine, 0.043 / 0.037 the repeat's), because I fit its star mass on the rings' own errors and the repeat on their full table. With the star mass not fitted both have 0.042 / 0.036.
3. The known answers were first written into OMW1's folder by a borrowed save routine and moved here unchanged. The Milky Way's rings are not in order of distance; two look-ups that assumed so were mended before any real step was measured.
4. The first `run` stopped after the canonical headline (p 0.161), because a comment had cut a line that only v10 uses. That line was mended and the whole run repeated; the headline is the same.
5. Section 5 uses the 44 galaxies of the main sample. All 80 that pass the same cuts give the same size and length (printed).
   The length found, 5 in ln r, is longer than any curve; only size^2 / length is measured. For the 17 rings that is what counts.
6. K1's planted misfit is a sudden step at 4.5 disc lengths; W2 also uses misfits that drift along the curve.
