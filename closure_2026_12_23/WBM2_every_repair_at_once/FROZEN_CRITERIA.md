# WBM2: both samples of wide pairs once more, with every repair at once

Part 4 of WBM1. Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED. kappa = 1/2,
5.41 and L* are FITTED. Footings are never pooled. Post hoc: every number below was seen in pieces first (list at the end).

## Why

The audit found faults that each move the value, but nobody has put all repairs together:

1. **One random draw.** The catalogue's last cut keeps a pair if the error of its scaled speed, from 212 random trials with one
   seed, is small enough. The registered seed gave an unusually high value (near sample, 1.1375 / 1.1575; many trials
   1.110 / 1.120).
2. **Gaia's parallax offset** (PZA1).
3. **A fault in the builder's motions:** it subtracts the two stars' motions although north and east are not the same
   directions at the two stars. The spurious part grows with separation. The shrinking or growing of a pair that moves
   along the line of sight is also left in.
4. **Hidden stars without the cut on fast pairs** (WBJ1, Addendum A).
5. **Orbit shapes.** Every sky so far gave close and wide orbits the same shapes. The directions of the motions say the widest pairs
   have rounder orbits. Rounder orbits have a higher middle speed, so Newton alone gives a rise toward weak pull.

## Pairs

Near (under 250 pc) and far (250 to 500 pc), from the candidates before the last cut. The last cut is made again with the
error from 8 times 1,000 trials. Then: Gaia's parallax offset, star by star (far: from the 8 most alike near
stars, as in WBJ1); motions subtracted as vectors in space, with the part from the measured radial speed and the pair's
common motion taken out; distance, separation, masses and speed again.

## Orbit shapes, from directions only

The share of eccentricities goes as e^alpha. For every pair, q = cos(2 psi), psi the angle between separation and motion: it knows
neither masses nor speed. Mean q in bins of separation (0.3, 0.6, 1.2, 2, 3, 4.5, 7, 11, 30 kAU) for the near and far wide
pairs and WBJ6's close pairs, beside made-up pairs with alpha = 0 to 3 that carry the same noise, hidden stars and cuts.
alpha(s) is a broken straight line in ln s with corners at 0.6, 2.5, 8 and 20 kAU, constant outside. All four samples are fitted together;
the errors of the corners go into the skies: each sky draws its own corners.

## Skies

64 per case, on the real pairs, made as in WBJ1 with the cut on fast pairs: hidden stars in 0.179 of the pairs (TRIP1's
population), noise, depth, all cuts. No line-of-sight speed term, because it is taken out of the data. Gravity: Newton, or the law
at the registered target on each footing. Near and far sky number i share their corners. The value is the frozen pipeline's gamma,
averaged over 32 (real) or 4 (skies) seeds of its error estimate.

## Reading

Joint residual of the two samples from Newton's and the law's mean sky, weights as in WBJ1, scatter taken from the joint skies,
the registered systematic errors (0.0412 / 0.0300 near, 0.0200 / 0.0279 far) fully shared. WBM1's words:

- FAVOURS NEWTON / FAVOURS THE BOOST: within 2 errors of one, 3 or more from the other, on both footings, and no row below
  changes that.
- LEANS NEWTON / LEANS TO THE BOOST: the same with 2 instead of 3.
- CANNOT TELL: anything else.
- FRAGILE: a voting row gives another word than the main case. The rows that do are named.

**Voting rows** (one change each): orbit shapes from the other sample's directions only; shapes as published by Hwang, Ting and Zakamska
(arXiv:2111.01789, table 1: 1.30, 1.32, 1.17 at 1 to 3.2, 3.2 to 10 and 10 to 32 kAU, with their errors); no hidden stars; hidden
stars in 0.373; only slow hidden stars (periods over 30 years, 0.14 of the near and 0.25 of the far pairs); near alone;
far alone; systematic errors doubled; the boosted sky lowered by 0.028 (a stronger pull that keeps the turning points of the
orbits); masses from a second relation.

**Shown, no vote:** the registered list of pairs; no parallax correction; motions as the builder made them; one shape
everywhere (1.35); thermal shapes.

## Checks before the real value is read

- K1: the registered lists give the registered values (1.1375 / 1.1575 and 1.0525 / 1.0450).
- K2: planted corners (1.5, 1.4, 1.1, 1.0) come back from made-up directions within 2 errors of the mean of 12 skies.
- K3: made-up Newton pairs and made-up boosted pairs with those corners, read by the whole chain (own directions, own corners), give
  the right side: mean distance from the truth under 0.5 errors (statistical errors only).
- K4: the two gravities lie at least 2 errors apart, all errors included; else no word is possible.

## Limits known beforehand

The same pairs as every earlier reading: this is not new evidence. The registered systematic errors already hold some of what
is repaired here, so they are on the large side. A law that changes orbit shapes is not modelled. Hidden stars that move like
nothing in TRIP1 are not covered.

## Seen before writing this

All of WBJ1 to WBJ6 and the audit: with the repairs one at a time near 1.09 / 1.12 and far 1.05 / 1.02; an attacker's
Newton skies with shapes from directions at 1.09 near and 1.06 far, with a steeper fall of alpha than the published one.
Form B predicts Newton for wide pairs: Newton here is no win for it, and a boost would not show that it is wrong
about galaxies. My guess: Newton within 2 errors on both footings, the law at 2 to 4, FRAGILE by the orbit shapes.
