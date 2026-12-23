# KMP2 departures and open choices

1. The full All Digital HI catalogue was not fetched; the Cosmicflows-4 table made from it (tilt 45 and up, checked widths) stands for it.
2. VizieR's main server was down; tables came from its mirror at Harvard: Cosmicflows-4 (J/ApJ/902/145), HIPASS (VIII/73, VIII/89). HI-MaNGA from the SDSS server (DR17, v2_0_1). About 4 MB, kept in `_external_data/kmp2`, not in git.
3. WALLABY's table on disk lists no width error or signal; its discs are taken as good. HIPASS lists none for the width; the usual formula from peak signal and line edges is used. HI-MaNGA: twice the error of the velocity.
4. Edge-on discs, looser cuts and the honest spreads (`kmp2_check.py`) were added after the first count. The word uses the frozen rule only.
5. The spreads come from KMP1B's samples, already read. DESI's list was rebuilt with DTF1's program in a scratch copy that saves errors, not speeds; hydrogen masses there are typical ones for the star mass.
6. Catalogues with fewer than 150 usable discs are left out of the expected error.
