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
