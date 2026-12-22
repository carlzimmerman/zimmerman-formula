# SYN14: where the run departs from FROZEN_CRITERIA_SYN14.md

Written before the real fit was opened (mocks only). Later additions are dated below the line.

1. **Pull solver (section 2, item 3).** The rule asks for SYN12's grid solution within 20 per cent, or a stated scale. For lone discs the median of fast over grid is 0.81 (n = 8) and 0.83 (n = 10): inside. For group members it is 2.95 and 1.75: outside. The reason is the grid. Its cells (0.33 Mpc and finer) smear close neighbours, and it moves
   toward the fine answer as the cells shrink (grid over reference 0.33 at 256 cells a side, 0.58 at 384). In place of a scale, a finer reference decides: the masses kept as points, only the smooth reach term on a 0.125 Mpc grid. Fast over that reference: members 1.00 and 1.00, lone 0.89 and 0.95. Exact two-body force: 0.977 to 0.999. **No scale is applied.** It follows that SYN12's own pulls for group members were too small, by 2 to 3 at the median.
2. **The paper's suppression (section 5).** First comparison: mine 1.27 times theirs, outside the 15 per cent. Theirs contains the image step (seeing, pixels, a window that clips the light); mine did not. The image step is now taken, disc by disc, from their run without self-gravity. Then 1.147, just inside. My rings are softer than theirs by that amount, so my bends are up to 15 per cent large; the 0.55 of section 4 covers it.
3. **"Can hold" (section 2, item 6)** was not given a number. Used: a disc is taken out when the median size of its extra pull over the draws is above half of the largest mean pull its cold halo can give it.
4. **Live halo.** The first version placed the halo's centre by the disc's mass; it is now placed so that the forces balance exactly. The bends are the same to nine digits, because a common shift does not enter w1.
5. **The paper's outlier list** is applied throughout (its seven rows are not in the 3,968). It is not a separate run.
6. **Close neighbour on the sky**: any listed galaxy within 60 arcsec or 6 half-light radii.
7. Added, not in the rules, for information only: the same likelihood with the draws summed one by one in place of a Gaussian spread.

---
Added 2026-12-22, after the real fit was opened; none of these changes the word.

8. **The first real run stopped after the eight word fits** on a slip in how the control lines were called (an argument out of place). Mended, rerun; the word fits are the same.
9. **Sign-flip error.** In the sabotage run it blew up (errors of 4 to 110): the search for each flip's best A ran off its range. The range is now wider and the last step bounded. On the real data the numbers moved in the last digit only.
10. **The frozen rule could not have said SEEN.** With a signal of A = 1 in the data, a sign-flipped forecast can still soak it up through the A^2 x spread term, so the flip error grows to 0.3 to 0.7 and, being the larger one, it counts. The sabotage run therefore reads A = 1.09 with a likelihood error of 0.04 but the word NO POWER. The word from the likelihood error alone is now printed beside it. This flaw works against the theory only if a signal is there; on the real data the two errors agree (0.0335 and 0.0351), so it had no part in the result.
11. **Added after the word, information only** (`syn14_extra.py`): row order and disc directions against outside tables, r against i band, a fit that does not know the sign, halo masses from 0.03 to 3 times the paper's.
12. **Second live halo, added after the word** (`repeat/live*.py`, `syn14_compare_live.py`): derived blind, softer than the first by a quarter. The word holds with it. Two sentences of RESULT.md were loosened: at most 12 per cent of the forecast bend, not 8; and a small halo of 0.03 times the normal mass is not even strained for sure.
13. **Thin against small halos, added after the word** (`syn14_thin.py`; `syn14_extra.py` part 4 is the small case). RESULT.md had said that 0.1 of the normal halo is ruled out without saying that it meant a smaller halo of normal density. Another session caught it. The word, given for the paper's halo, does not change; its reach does: normal halos down to about half, not thinner ones. The largest pull in `syn14_thin.py` uses slope 0.5 for both slopes, as in `syn14_fit.py`.
