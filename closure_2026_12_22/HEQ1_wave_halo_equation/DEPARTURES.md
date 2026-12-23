# HEQ1 departures and choices

**D1, before any run, 2026-12-22.** The frozen page does not say at which star scale "the best single a_e" is read. Fixed now: the grader's star-scale step nearest 0.5 for every galaxy (its usual value), its own weights, all its usable points. MUTATE exits 1 by design.

**D2, before any run.** Item (i) beside the card (halo mass after star mass) is run on G10a and on the a_e fit. For the Milky Way the grader holds only the total ordinary mass, so its star-mass version is not run.

**D3, after the canonical run.** The side row on star mass (no vote) used Moster's relation the wrong way round. Its first output, G10a 0.2514 and a_e at the end of the grid, is void; repaired and run again on both footings. Nothing else in the outputs changed.

**D4, after both runs.** The frozen page left out that a halo tightens round its galaxy. `ADDENDUM_A1.md`, committed alone before its numbers. The frozen words come first.

**D5, after the words.** `heq1_after.py`: the Milky Way's halo within the usual scatter, and the a0 the measured discs ask for by size. No vote.

**D6.** The frozen page asks in L2 for v^4/(G M). The Lean file proves the same through the a0 that each place asks for (`asks_copy`, factor s^3) and gives the total ordinary mass of the copy as well (`mass_copy`, factor s).

**D7, after the review.** The card program printed LEVEL where form B's counts are met exactly; the frozen words are BETTER, WORSE, else TRADE, so it now prints TRADE. The reading of G13 that form B's own cell gets was added beside the frozen words. `wave_add` was added to the printed axioms, and two docstrings were made exact.
