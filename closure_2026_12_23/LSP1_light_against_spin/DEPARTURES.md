# LSP1 departures and notes

- N1. The programs were on disk when the criteria were committed; they had been run for the forecast, the planted signal and the null checks only.
- N2. A first set of random points was drawn over the whole of DECADE's sky, which is poorer than where DESI's galaxies lie; replaced by points 0.4 to 1.2 degrees from each lens before the criteria were written.
- N3. After the reading, no vote: `lsp1_after.py` (repair, near and far sources), `lsp1_after_speed.py` (speed simulated halos would give the discs), `lsp1_after_far.py` (light beyond 300 kpc).
- N4. A first version of the table in `lsp1_after_far.py` was wrong: WFI7's routine for the law's light is right only for rings inside the cut of the extra mass. Put right there. The reading cuts at 1,000 kpc and its outermost point lies at 937 kpc, so it is not touched; no other lane's program calls the routine with a smaller cut.
- N5. The criteria say 638 DECADE blocks. The list names 880 files; the program reads the 638 that hold sky near lenses (50.9 of 81.5 million shapes). The blind program read all 880.
- N6. The blind program has no list for the row "lone by WFI7's rule", so that row has one program only.
