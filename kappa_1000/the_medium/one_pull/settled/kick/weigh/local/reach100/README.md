# The local action with a reach of 100 kpc (28 December 2026)

**YES, AT A PRICE, on both footings and in two programs: with a reach of 100 kpc nothing fails in the clusters it was made for. By the letter it is FRAGILE, because of one row, light clusters. That row asked at places outside the cluster; at the right places it passes there too.**

**What this does not say:** that nature asks for 100 kpc. The reach was chosen after Virgo had pressed on 200. Nothing was run in motion, and the action's own field equations were not solved.

Lines first: [LINE_100.md](LINE_100.md), committed before the new runs; what was known already is listed there. Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The letters ([grade.out](grade.out))

| canonical / alt, program one and two | reach 100 kpc | reach 200 kpc | line |
|---|---|---|---|
| Does it weigh right, worst wave | 0.01 per cent, PASS | below 0.005, PASS | 2 |
| Bunching of matter | 0.72, 0.68 / 0.70, 0.65, STRAINED | 0.66, 0.68 / 0.63, 0.65, STRAINED | FAIL above 1 |
| Holes in the surfaces, mean | 0.21 per cent, PASS | 0.02, PASS (made without a reach) | 2 |
| Share of a cluster that keeps the law | 0.15, 0.13 / 0.15, 0.13, SAFE | 0.05, 0.04 / 0.01, 0.01, SAFE | 0.40 |
| Hearts of discs in clusters, miss in errors | 0.2, PASS | 0.2, PASS | 2 |
| **Discs in clusters further out, miss in errors** | **0.2, 0.4 / 0.3, 0.5, PASS** | 1.8, 2.3 / 2.0, 2.5, PASS and STRAINED | 2 |
| Push on the gas of clusters over its heat | 0.12, 0.17 / 0.16, 0.19, PASS | 0.07, 0.07 / 0.11, 0.10, PASS | 0.3, FAIL above 3 |

**What gets better:** discs inside clusters. **What gets a little worse:** bunching in program one, holes, the share of the cluster with the law on, and the push on the gas. None of them fails.

## Rows

| reach 100 kpc with | canonical | alt | |
|---|---|---|---|
| smoothing 1 or 10 kpc | YES, AT A PRICE | YES, AT A PRICE | with 200 kpc, 10 kpc gave STRAINED / NO |
| clusters of 1e14 or 10^14.5 Msun (ordinary matter) | YES, AT A PRICE | YES, AT A PRICE | with 200 kpc, the heavy ones gave STRAINED. In the lighter ones one program has the share with the law on at 0.55, STRAINED |
| **light clusters, 10^13.5** | **NO** | **NO** | share with the law on 0.69, 0.73 / 0.65, 0.73, limit 0.64 |
| **reach 70 kpc** | YES, AT A PRICE | YES, AT A PRICE | holes not made again for 70 |

**So the reach has room: 70, 100 and 200 kpc pass, 50 is NO on canonical, 400 is NO on both.** At 200 Virgo presses on alt. With 100 the action no longer hangs on the smoothing, or on how heavy the main cluster is.

## The light clusters

The row puts its galaxies 1 to 2 Mpc from the middle, as all rows do, and takes the worst place. The edge (r200) of this cluster is at 1.2 Mpc. Galaxies outside it keep their law, some more of it than when alone, and that made the NO.

**Asked again at the matching places, 0.56 to 1.12 Mpc (after the grading, no vote, [places.out](places.out)): the share is 0.03 at most, limit 0.40.** The push on the gas is harder than in heavy clusters, up to 0.65 of its heat on canonical and 1.3 on alt: strained, no FAIL (3).

I should have moved the places when I wrote the line. The word FRAGILE stays, since the lines were fixed.

## Holes

12 of 320 made-up galaxies and groups have one, against 4 before. The worst case lost 37 per cent of its lit volume. **With cells half as wide ([holes_fine.out](holes_fine.out), no vote) that hole is gone,** 5 of the 12 stay, each costs 1.5 to 2.9 per cent, and in the first 64 cases no new one appears.

## Where 100 kpc can still be caught

**In small discs inside light clusters.** At the matching places a galaxy of 1e10 Msun loses 17 to 25 per cent of the law's pull at 10 kpc and 39 to 55 at 20 kpc. In the main cluster it is 0 to 6 per cent at 10 kpc and 20 to 33 at 20. This is the forecast; no data were looked at. [Counted the same day](light/README.md): ALFALFA has only 14 such discs, but the FASHI survey has 160 hydrogen sources there, 64 of them now with a usable tilt. That is about an even chance to press the action hard; more tilts are needed.

## Slips

- The places in light clusters, above.
- When I joined the files, the heading that names the reach of 70 kpc was missing, so the first grading said NOT RUN for two letters. Heading added, grading program untouched.
- **On the [Virgo page](../virgo/README.md) I had written that a reach of 100 kpc "or less" passes.** With 50 kpc the weighing check fails on canonical (24 per cent off in the worst wave). Corrected there.

## Files

`run100.py` (the programs of the page before, only settings changed), `after.py` and `after_places.py` (beside, no vote), `clusters.out`, `bunch.out`, `holes.out`.
