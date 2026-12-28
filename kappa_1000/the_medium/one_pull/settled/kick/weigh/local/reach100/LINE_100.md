# The local action with a reach of 100 kpc: lines, written before the new runs (28 December 2026)

**Question.** With a reach of 200 kpc the [local action](../README.md) passed its lines, but small discs in Virgo [press on it](../virgo/README.md). 100 kpc takes that pressure away. Does the action then still pass everything else, and how much room is there on both sides?

**What this is not.** The reach is now chosen to fit. A pass shows that nothing stands against 100 kpc, not that nature asks for it.

## Already known, so not a prediction

- **Clusters of 10^14.25 Msun of ordinary matter, 100 kpc:** all of Z1, Z2, Z3, P PASS or SAFE, both programs and footings (a side row of the page before). P is 0.12 to 0.19 there, against 0.07 to 0.11 with 200 kpc.
- **Bunching, 100 kpc:** STRAINED, 0.716 / 0.699 (program one), 0.682 / 0.653 (two). FAIL above 1.
- **Weighing check, 100 kpc:** PASS, never off by more than 0.01 per cent.
- **With 50 kpc the weighing check FAILS on canonical,** 24 per cent off in at least one wave of 2,352, about eight reaches out around a galaxy of 10^11.5 Msun; on alt it passes. It stood in the [side run](../virgo/reach_bunch.out) of the Virgo page and I did not say so there. That far out nearby matter weighs more in the potential than the galaxy does, and the surfaces start to fold.
- **Virgo, 100 kpc:** CANNOT TELL on both footings, with hardly any loss forecast.

## New runs

| | what | line |
|---|---|---|
| **Q, holes** | the 320 made-up galaxies with companions and groups, now with surfaces of the potential with a reach of 100 kpc (the page before had no reach in this check) | PASS to 2 per cent, STRAINED to 10, FAIL above |
| **Z1, Z2, Z3, P** | reach 100 with smoothing 1 and 10 kpc; with clusters of 1e14 and 10^14.5 Msun; two programs | as in LINE_LOCAL |
| **Light clusters, new** | reach 100 with clusters of 10^13.5 Msun (2e14 in all). Their gas is cooler, so P should be hardest here | the same |
| **Reach 70 kpc** | Z1 to P, bunching and weighing check | the same |

## Words, as on the page before

- **YES, AT A PRICE:** weighing check and Q PASS, nothing fails in either program.
- **YES, STRAINED:** nothing fails in both programs, but the line above is not met.
- **NO:** something fails in both programs.
- **FRAGILE** if a new row changes the word (all but the last below).
- **Beside, no vote:** reach 200 with clusters of 10^13.5, to compare.

**Room:** the reaches that keep YES, AT A PRICE. 200 keeps it, 400 is NO (page before), 50 is NO on canonical. 70 is open.

**Expected:** YES, AT A PRICE 0.85. Not fragile 0.55; if fragile, by P in light clusters (0.25) or by reach 70 (0.2).

Lone galaxies, their light, groups, clusters and ellipticals in round lumps read the mass inside r whatever the reach, so they are not asked again. Nothing here is run in motion.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## Addendum, written AFTER the grading (28 December 2026). No line above is changed

1. **The row of light clusters asks at the wrong places.** All rows keep the galaxies at 1 to 2 Mpc from the middle, and Z1 takes the worst place. The main cluster's edge (r200) is at 2.1 Mpc, that of a cluster of 10^13.5 Msun of ordinary matter at 1.2 Mpc. So this row judges galaxies up to 1.65 times the edge. I should have seen it before. By the letter the row counts all the same. `after_places.py` asks again at the matching places, 0.56 to 1.12 Mpc, without a vote.
2. **Joining the bunching files:** the heading that names the reach was missing at first, so the grading said NOT RUN for two letters of the row of 70 kpc. The heading was added, the grading program was not touched.
3. **Holes on finer cells** (`after.py`, no vote): all cases that had a hole, and the first of every five, with cells half as wide.
