# WBM4 result: by the frozen lines THE PUBLISHED ONES HOLD, but only through pairs closer than 2 thousand au; for the widest pairs CANNOT TELL, and there both samples sit nearer to ours

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first; changes: `DEPARTURES.md`.
Own pairs: the same as in every reading before. Fresh pairs: 54,871 from the DR3 catalogue, no star in common with ours; they are fresh for our curve, not for the published one.

## The shapes: share of eccentricities e^alpha

| | 0.6 | 2.5 | 8 | 20 thousand au | all pairs beyond 4.5, against the published curve | against ours |
|---|---|---|---|---|---|---|
| WBM2 ("ours") | 1.40 | 1.56 | 1.02 | 0.84 | | |
| own pairs, full angle | 1.39 +- 0.07 | 1.45 +- 0.07 | 1.05 +- 0.10 | 0.89 +- 0.17 | -0.21 +- 0.07 | 0.00 +- 0.07 |
| fresh pairs | 1.14 +- 0.05 | 1.30 +- 0.07 | 1.14 +- 0.14 | 0.56 +- 0.27 | -0.15 +- 0.10 | +0.03 +- 0.10 |
| both | 1.23 +- 0.04 | 1.38 +- 0.05 | 1.08 +- 0.08 | 0.80 +- 0.14 | -0.19 +- 0.06 | +0.01 +- 0.06 |

- **The word.** Fresh pairs reject our curve (D 24.8) more than the published one (8.2); the line was 9 apart. That comes from close pairs, 0.3 to 2 thousand au. The line should have been put on wide pairs. With the same lines on pairs beyond 2 thousand au nothing is met:
  published 8.0 (own) and 3.9 (fresh), ours 1.4 and 7.0. That is **CANNOT TELL**.
- **Our values below 3 thousand au are too high** for pairs in general; WBM2's 1.56 at 2.5 comes down to 1.45 with the full angle and 1.38 with fresh pairs.
- **Beyond 4.5 thousand au** the fall is in both samples. Against the published curve it is 3 errors, about 2 with the published errors counted. WBM2's "40.5 against 12.6" left those out and is too strong.
- **One power law is not enough** below 4.5 thousand au in our pairs (gain 57 and 17, line 11.8): some 4 to 9 per cent more nearly circular and about 5 per cent more very eccentric orbits. Beyond 4.5 it is enough. It moves gamma by under 0.01.

## A second program (`wbm4_second.py`, by the checker, no vote)

Own choice of fresh pairs (83,343 instead of 54,871, wider limits), own vector motions, own orbits, own fit; no noise trials and no cuts in the made-up pairs. Its fit is steady to 0.06 (`wbm4_second_bias.out`).

| thousand au | fresh | own | published curve there | WBM2 there |
|---|---|---|---|---|
| 0.3 to 1 / 1 to 2 / 2 to 4.5 | 1.22 / 1.28 / 1.33 (+- 0.04 to 0.06) | 1.59 / 1.47 / 1.57 (+- 0.07) | 1.30 / 1.30 / 1.31 | 1.40 / 1.50 / 1.50 |
| 4.5 to 11 | 1.22 +- 0.10 | 1.15 +- 0.09 | 1.30 | 1.11 |
| 11 to 30 | 0.97 +- 0.15 | 1.01 +- 0.14 | 1.18 | 0.88 |

Beyond 4.5 thousand au both together lie -0.14 +- 0.05 from the published curve and +0.08 +- 0.05 from WBM2's. So the fall is real in both samples, about half to two thirds as deep as WBM2 had it, and the split between own and fresh pairs at close range comes back too.

## Why the two differ

Mostly they do not. The published recipe on the DR3 catalogue (main sequence, under 200 pc, motion over 3 errors) gives 1.22, 1.24, 1.12 +- 0.13 against the table's 1.30, 1.32, 1.17 +- 0.15. Our pairs in those bins give 1.41, 1.25, 0.92 +- 0.12. No step moves the
answer by more than about 0.1: DR3 to DR4 motions 0.06, vector subtraction 0.00, noise and cuts 0.02. What is left is which pairs are used, chance (1.3 errors in the last bin), and the wide last bins, which hide the fall. The paper's own list of cuts is not in our records, so this is a near copy.
Without a distance limit or noise model the recipe gives 0.6 to 1.05: faint pairs are blurred.

## Hunt for fakes: none found

Change of alpha at 8 / 20 thousand au: motion errors 1.2 times -0.01 / 0.01, 1.5 times 0.00 / -0.04; plain subtraction 0.01 / -0.03; chance pairs 0.00 / -0.01; hidden stars at most 0.01 / 0.01; fast cut 0.01 / -0.02; parallax cut -0.03 / 0.01. Reason: at alpha = 1 directions are random anyway, so blur only pulls toward 1 and cannot give less.
To fake 1.0 out of 1.3 nearly every pair would have to be wrong. Of 15 splits none reaches 3 errors; the largest is speed along the line of sight unknown (114 pairs, 2.1); motion error: -0.20 +- 0.14.
**The splits are weak** (0.14 to 0.21 in alpha), and even errors 1.5 times too small would not show in them.

**The Galaxy's tide may be the reason for the fall:** it turns 1.31 into 1.11 to 1.15 (+- 0.03) at 8 to 30 thousand au within 5 Gyr, in a simple model. That is real rounding, in Newton's gravity.

## If the law were true

Boosted orbits look more eccentric: pairs with 1.02 and 0.84 at 8 and 20 would be read by Newton's orbits as 1.34 and 1.03 (canonical), 1.36 and 1.13 (alt). So under the law the true shapes would be 0.78 and 0.68 / 0.77 and 0.60. Rounder orbits are faster, true orbits in the boosted pull slower than our shortcut; the two cancel. **Reading with Newton's
orbits does not hide a boost.** The angles alone do not prefer either law beyond 4.5 thousand au. A pull that is not round raises alpha at 15 and 30 thousand au by 0.1 to 0.26 in 1 Gyr; it is not in the skies.

## Share of the law's boost (0 Newton, 1 the law), systematic errors included

| shapes | canonical: together / near / far | alt: together / near / far | word |
|---|---|---|---|
| WBM2's | 0.15 +- 0.24 / 0.23 +- 0.37 / 0.12 +- 0.24 | 0.15 +- 0.20 / 0.32 +- 0.26 / 0.03 +- 0.23 | FAVOURS NEWTON |
| **own and fresh** | **0.27 +- 0.22** / 0.36 +- 0.38 / 0.24 +- 0.22 | **0.25 +- 0.20** / 0.43 +- 0.27 / 0.13 +- 0.22 | FAVOURS NEWTON |
| own, full angle | 0.25 +- 0.24 / 0.32 +- 0.37 / 0.21 +- 0.24 | 0.23 +- 0.20 / 0.40 +- 0.26 / 0.11 +- 0.23 | FAVOURS NEWTON |
| fresh alone | 0.22 +- 0.23 / 0.35 +- 0.39 / 0.17 +- 0.23 | 0.22 +- 0.21 / 0.43 +- 0.28 / 0.09 +- 0.23 | LEANS NEWTON |
| freed law of e | 0.28 +- 0.24 / 0.35 +- 0.38 / 0.25 +- 0.26 | 0.28 +- 0.21 / 0.44 +- 0.28 / 0.16 +- 0.25 | LEANS NEWTON |
| boosted orbits, shapes read with them | 0.25 +- 0.22 / 0.26 +- 0.41 / 0.25 +- 0.22 | 0.22 +- 0.21 / 0.39 +- 0.30 / 0.13 +- 0.22 | FAVOURS NEWTON |
| boosted orbits, our shapes kept (not consistent) | 0.33 +- 0.29 / 0.34 +- 0.51 / 0.33 +- 0.29 | 0.30 +- 0.25 / 0.51 +- 0.36 / 0.17 +- 0.27 | CANNOT TELL |
| published | 0.56 +- 0.23 / 0.62 +- 0.40 / 0.54 +- 0.23 | 0.49 +- 0.21 / 0.66 +- 0.28 / 0.39 +- 0.22 | CANNOT TELL |

Every new reading moves the share up, from 0.15 to about 0.25: still a lean to Newton, a weaker one, FRAGILE. Newton for wide pairs is what form B predicts, so this is no win.

## Checks and limits

K1, K2, K3 pass. K4: errors 1.5 times too small do NOT show in the split. Not explained: own close pairs are more eccentric than fresh ones of the same brightness (1.56 +- 0.06 against 1.24 +- 0.05 among the faintest). Orbit sizes are WBM3's, read with WBM2's shapes, not read again.
The guess beforehand held for the wide pairs.

Files: `wbm4_data.py`, `wbm4_engine.py`, `run_libs.sh`, `wbm4.py`, `wbm4_wash.py`, `wbm4_after.py`, with `.out` and `.json`; stores in `_external_data/wbm4/`.
