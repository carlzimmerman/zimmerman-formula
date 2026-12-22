# SUP1 departures

Written before the pair's tangential shear was read, except where marked.

- **D1.** 2,396 pairs, not about 3,380: the rule that no third galaxy stands near applies to both members, and the first count applied it to one.
- **D2.** Check (d): against GAP1's table the outermost ring gives 0.934, outside the 3 per cent. The cause is the shape of the cut (a ball of 1 Mpc there, a slab of +- 1 Mpc here): with both cuts at 3 Mpc the five rings give 0.999 to 1.001. Read as PASS.
- **D3.** The law's forecast is averaged over three radii inside each ring instead of one, because a member can sit on the ring's middle radius.
- **D4.** Depth between the members beyond 1.6 Mpc is set to 1.6 Mpc in the law's forecast (Q is 0.96 to 1.02 there); depths come from simulated pairs near the same projected distance.

## Amendment A1 (committed with the first checks, before the pair's tangential shear was read)
The checks showed that five singles per member and one random point per single leave the SUM with an error of about 30 per cent per ring (`sup1_checks_before_A1.out`, check (b) 1.33 +- 0.63). That is a waste: 77,782 singles are there. Changed to **20 singles per member** (drawn with replacement if between 5 and 19 fit) and **two random points per single**. Windows, rings, weights, rows and words unchanged. The singles' signal was seen in that output; the pair's was not.

**Power, known now:** the forecasts are 0.77 (law, both footings) and 0.97 (simulated universe), not 0.71 and 1. They lie 0.2 apart, and the noise on Q is about 0.15. This run can lean; it cannot settle.

**After A1, still before the pair's shear was read:** check (b) reads 0.752 +- 0.104, 2.4 errors from 1. It passes the frozen line of 3 errors but is not clean: the jackknife error may be too small.

## Addendum A2, after the corrected numbers were read
- **D5.** Q moved by 0.075 between the two sets of masses with pooled draws; A2 expected less than 0.05. `sup1_a2_why.py` was written after that was seen, to find the reason; it sets no word.
- **D6.** `sup1_a2.py` pool and word were written after A2 was committed and after the pair lists on corrected masses were counted, and before any lensing number on them was read.
- **D7.** RESULT.md said "in two web searches"; only one was about this ratio. Corrected.
