# LBL1, rule M: MISSES. One bit that changes its halo turns the whole galaxy

Information only; adopts nothing; no gate word moves; kappa = 1/2, the ratio 5.41 and L* are FITTED. Alt only. 31 December 2026. [Frozen page](FROZEN_CRITERIA_M.md), [stamp](FREEZE_STAMP_M.txt) 22:51, before any run of this rule. One more version of the joining rule, made after failures were seen; it is closed.

**The rule:** two cold bits can come to share a halo only if each is too slow to climb out of the other's: w^2/2 < the smaller of the two depths of push at that place, **w the speed of the two bits against each other.**

## What came out

Draw 1, 10,000 cold bits. Mass at the end over the start, dex, mean of the last five outputs.

| galaxy, orbit | rule | inside 4/3 Re | 10 kpc | 30 kpc | 100 kpc | end: galaxy's / cluster's / broken |
|---|---|---|---|---|---|---|
| 1e11, 1000 to 150 | M | **-0.402** | -0.530 | -0.941 | -1.353 | 0.00 / 0.68 / 0.32 |
| | RULES.md | -0.057 | -0.062 | -0.234 | -0.484 | 0.16 / 0.01 / 0.83 |
| 1e11, round at 500 | M | -0.014 | -0.042 | -0.344 | -0.751 | 0.01 / 0.78 / 0.21 |
| 3e10, round at 500 | M | -0.033 | -0.248 | -0.673 | -0.986 | 0.01 / 0.83 / 0.17 |
| | RULES.md | -0.018 | -0.049 | -0.289 | -0.542 | 0.22 / 0.04 / 0.74 |

Read as the frozen page reads it, cluster over alone with the same rule ([grade](grade_m.out)): **-0.380** on 1000 to 150, +0.009 and -0.020 on the two round orbits. The lines are -0.035 and +0.045. A lone galaxy keeps its weight: +0.003 and +0.004 dex from RULES.md (line 0.02).

**One orbit of three is out, by far: the deep one. So the rule misses.** On the two round orbits the inner mass stays inside the lines, though the galaxy has next to no charge of its own kind left: near the middle the stars weigh most. Farther out both lose much more than under RULES.md.

## Why: a seed

The run on 1000 to 150 was made again with counters up to 1.2 billion years, number for number the same ([count](count_m.out), [program](count_m.py)).

| billion years | galaxy's bits | turned into the cluster's by the cluster's own charge | turned by a touch inside the galaxy |
|---|---|---|---|
| 0.6 | 10,000 | 0 | 0 |
| 0.7 | 9,973 | **1** | 0 |
| 0.8 | 9,574 | 1 | 238 |
| 0.9 | 8,065 | 1 | 1,230 |
| 1.0 | 6,582 | 1 | 2,020 |
| 1.2 | 3,200 | 1 | 4,868 |

One bit has a slow touch with the cluster's settled charge and goes over. **It goes on flying with the galaxy.** Its neighbours meet it slowly, since they fly along too. The condition holds, the height falls towards the cluster, and they go over as well. Each new one does the same. In half a billion years one seed has turned half of the galaxy, and the galaxy has then no push and no wall of its own.

**What it teaches.** Two bits in one place that fly together are slow against each other, whatever their labels are. So the speed of two bits against each other says nothing about which halo can hold which. The speed has to be taken **against the other halo**, that is against a frame u_k which that kind of charge itself carries at the place: |v - u_k|^2/2, not w^2/2. At 0.7 billion years that galaxy flies at 1,305 km/s, and the cluster's push there stops 736 km/s: against the cluster's frame its bits would not have passed. At the deepest point it is 2,129 against 1,219.

## Two more weak points, on paper, not run

- **No growth.** The depth of push at a place is the climb from there to the halo's edge in the whole pull. So rule c takes in a broken bit only if its own motion could not carry it past the edge. What falls in from outside the edge always has more: a halo at rest takes in nothing (proved in [Obstruction.lean](../Obstruction.lean), `what_falls_in_never_settles`).
- **Two halos in one place.** Where D_k is below D0 a kind has no push, so its depth is nil and rule b stops. Rule d lets its bits go only when D_k is below D0/2 everywhere. Between the two, a rest of roughly 5 to 10 per cent of a second kind stays.

## Departures

1. Three of the six orbits were run, not all. Every orbit had to be inside the lines, so the other three could not change the word.
2. The sabotage runs were not made either. They were there to show that the test can fail; it has failed. That it can also be passed is shown by RULES.md in the same program ([../grade.out](../grade.out)).

## Limits

10,000 bits instead of 80,000, one draw, set P, alt only. The cluster is a table, not bodies. My readings where the rule is silent are on the frozen page; none of them touches the cause above, which needs rule b alone.
