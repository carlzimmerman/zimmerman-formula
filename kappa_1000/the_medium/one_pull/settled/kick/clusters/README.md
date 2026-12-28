# Measured clusters against the kick (26 December 2026)

**CURED at 300 km/s by the lines fixed beforehand, FRAGILE. With a kick of 300 the law stays off in a cluster, and ordinary gravity with the cold dark energy that belongs to its ordinary matter gives the pull that is measured, by hot gas and by light, in two programs and on both footings. The law alone is 2 to 4 times too weak there. But this is no win over ordinary halos: inside a cluster this clock *is* one. And the room is small. From about 350 km/s groups of galaxies come out too light. Galaxies of 1e12 Msun need at least 240. So the kick has to lie between about 240 and 300 to 350 km/s.**

**Added the same night: [the galaxies inside clusters](../zones/README.md) break it.** They leave their zones behind when they fall in. That keeps the clusters right, but the galaxies should then turn slower than those outside, and measured ones do not.

Rule and lines first: [LINE_CLUSTERS.md](LINE_CLUSTERS.md) (8bba2265de). Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The four numbers

Measured pull over predicted, as a natural logarithm: 0 is right, +0.69 is a prediction too weak by two. The prediction uses each cluster's measured ordinary matter and nothing else about it.

| canonical / alt | 12 by gas, outer | 12 by gas, inner | 11 by light, outer | 11 by light, inner | worst |
|---|---|---|---|---|---|
| **kick 300** | **-0.07 / -0.08** +- 0.16 | **-0.02 / -0.02** +- 0.26 | **-0.06 / -0.07** +- 0.17 | **+0.12 / +0.22** +- 0.26 | **0.5 / 0.8 errors** |
| kick 300, program two | +0.02 / +0.02 | -0.13 / -0.13 | +0.18 / +0.18 | +0.03 / +0.03 | 1.0 / 1.0 |
| the law alone | +0.71 / +0.63 | +1.21 / +1.14 | +1.12 / +1.04 | +1.34 / +1.27 | 6.9 / 6.4 |

Inner is 0.1 to 0.3 of R500 (light: 100, 200 kpc), outer 0.5 to 1 (400, 600 kpc). Most of each error is the common one I set beforehand (0.15 outer, 0.25 inner). The outer gas number was nearly known (LCR1); the other three were not.

## How strong the kick may be

| kick, km/s | big clusters, worst of the four, canonical / alt | 20 groups, canonical / alt | word |
|---|---|---|---|
| 200 | 0.5 / 0.8 errors | 0.2 / 0.2 | CURED |
| **300** | 0.5 / 0.8 | 1.0 / 0.9 | **CURED** |
| 350 | 0.5 / 0.8 | **3.2** / 2.9 | **NOT CURED** / CURED, just |
| 400 | 1.2 / 1.3 | 4.5 / 4.1 | NOT CURED |
| 500 | 2.8 / 2.8 | 4.7 / 4.3 | NOT CURED |
| 650 | 4.8 / 4.5 | 4.7 / 4.3 | NOT CURED |

- **Ceiling 300 on canonical, 350 on alt,** set by the groups. The big clusters alone would allow 500.
- **Floor:** all measured discs need 191, galaxies of 1e12 Msun 240 ([the kick's page](../README.md)). **A galaxy of 1e11 that gathered near z = 4 needs 341, and there is hardly room for it.**
- **FRAGILE:** if every group gathered twice as late, the law is on in all of them already at 300, and they are too light by 4.7 / 4.3 errors. All other rows stay CURED ([read_canonical.out](read_canonical.out), [read_alt.out](read_alt.out)).
- **The groups lean on their stars,** which the table does not give; I took 0.4 of the gas. With stars equal to the gas at R2500 the law alone still fails there (3.8 / 3.3 errors), with twice the gas it does not (2.6 / 2.2, [groups_stars.out](groups_stars.out)). With that many stars there would be no ceiling from groups, and the big clusters would set it, near 500.
- Program two puts groups at R2500 at about 2.6 errors for 300 already, 4.0 / 3.7 for 350 (lump by ordinary mass only, the harder of my two choices).

## What could still spoil it

- **Real clusters are built of galaxies and groups that already have the law on.** My lumps are smooth. A standard count says 0.42 to 0.44 of a cluster sat in such lumps at z = 1 ([lumps.out](lumps.out)). If their zones stay on, the clusters are 1.0 to 2.1 errors too light: still allowed; the limit is 0.64 to 0.84 at 3 errors. If zones outlive every meeting the share could be about 0.77, and that is over the limit for the clusters weighed by light. **Whether zones survive a meeting was not known here. They do not: [zones](../zones/README.md), two programs.** So the share stays near zero, and [a quicker switch](../zones/SWITCH.md) does not change that: 0.01 to 0.06 even when it answers at once. My rule keeps them only while the clock rests, and it cannot rest where it opens or closes by more than 0.008 km/s per kpc. The strain of the cluster's pull does not switch them off beyond 100 kpc.
- **The very middle, afterwards, no vote.** Within 14 to 50 kpc the law alone is too weak by about 3 ([centre.out](centre.out)). In some of my lumps the law is on there. In the measured clusters it could not stay on: the strain passes the clock's own limit in 26 of 27. That limit was set by hand long before.
- **Galaxies inside clusters** would be pulled by the law alone if they keep their zones, so more weakly than the gas. **Tested since: they do not keep them, and are left with less than the law. [Measured galaxies in clusters](../zones/README.md) show no such loss. [Zones that travel](../zones/travel/README.md) keep these clusters right, but their edges push too hard on the gas if the switch reads ordinary matter. Read from all matter, it [failed at first](../weigh/README.md), with model galaxies far too wide. [With galaxies of measured size](../weigh/real/README.md) nothing fails in both programs, but it is not clean either: STRAINED or CANNOT TELL, fragile, and about one galaxy in six loses its one steady pull to the push of the switch (no vote). [A switch that weighs a whole closed surface at once](../weigh/smooth/README.md) stops that: FOUND by its lines, fragile, and not local.**

## What it means

- The kick's page said clusters would no longer be too light. That is now compared with measured ones and holds.
- The price is a kick within a narrow range, by hand, and a clock that says nothing new about clusters.
- **Something to look for:** at 300 the law should give way to ordinary halos between about 4e12 and 2e13 Msun of ordinary matter, and groups that gathered late should follow the law while early ones do not. An ordinary halo has no such step.
- kappa is not derived.

## Weak spots and slips

- Lumps are round and smooth, and their halo inside 100 kpc is only roughly right. Program two uses the standard halo shape instead.
- The lensing clusters are matched by ordinary mass inside 600 kpc, where real gas is more concentrated than in my lumps. That makes three lumps far too heavy (10^15.4). Program two does not do this and agrees.
- With the law off the two footings should give the same numbers. They differ by 0.1 at 100 to 200 kpc: noise of the lumps, inside the error.
- CLASH clusters lie at z = 0.2 to 0.7; I used lumps at 0.2.
- Program two first died on a missing function, then on a cluster without a file (Hydra A). Mended before it gave any number.
- Program two shares the measured files and the cold share with program one.

## Files

`grid.py <footing> <usual|early|late> <v_k> ...` (lumps, from `../kick.c`), `clusters.py forecast | lumps | read <footing> main|ceiling|rows|phi`, `second_clusters.py runs <footing> <v_k> ... | read`, afterwards `centre.py`, `groups_stars.py`. Where the law is on in every lump: [zones.out](zones.out). Runs outside git in `_external_data/kick_clusters`.
