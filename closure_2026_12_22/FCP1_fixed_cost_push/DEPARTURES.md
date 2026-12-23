# FCP1 departures from the frozen page, and choices it left open

Written as they happened.

1. **Check (b), second half, was badly set.** It asked that y0 = 50 give no slow fall (0 to 0.05). It gives 0.13 on alt. The program is right and the check was wrong: whatever y0 is, the push stays on where the cold charge's own pull is near a0, and a few heavy simulated halos have such centres. 46 of 11,486 pairs move differently, all of them inside each other's centres. Added in its place: zones shrunk to nothing must give the run without a push to 1e-6 kpc. Seen before any graded pair number, after the light.
2. **Order.** Light was computed first (14 seconds), then the pairs' known answers, then the pairs. The page was frozen before all of them.
3. **Clusters are counted more mildly here than in KWH1.** The frozen page counts the cold mass inside R500 only. KWH1's statistic also asks for the right amount inside 100 kpc. So C here (2.9 / 2.4) and C there (3.5 to 9) are not on one scale. No word may be compared across.
4. **Rows carried on to y0 = 0.13 and 0.185 after the main pair run.** They were first set to run from 0.03 to 0.10. The best y0 on canonical came out at 0.13, so the rows would have missed it. The range is the frozen page's own; no rule changed.
5. **`fcp1_own.py` was written after the main pair scores were seen.** It has no vote. It asks how much the word hangs on who pushes: first only the halo that light gives each galaxy pushes and the rest of the pair's weight falls freely; then the pair weighs nothing but those two halos.
6. **The frozen pair row pushes more than the equation does.** It pushes all charge inside the pair's distance; the equation says that charge beyond a zone is not pushed. Seen while writing the page, after the scores. The frozen row keeps the vote. `fcp1_pairs.py strict` counts only the charge inside each zone, for all ten y0, and is reported beside it with no vote.
