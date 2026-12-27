# Do galaxies keep their settled zones when they fall into a cluster? (26 December 2026)

**No. IT COSTS THE GALAXIES, by the lines fixed beforehand, on both footings and in two programs, FRAGILE. A galaxy that falls into a cluster leaves its zone behind. That keeps clusters right, but the galaxies inside are left with ordinary gravity on hardly more than their ordinary matter. They should then turn clearly slower than galaxies outside. They do not. So the clock with the kick, as it is written, cures clusters and breaks the galaxies in them.**

**One way out is open and not decided: a switch that answers 10 to 100 times quicker. My two programs do not agree on it.**

Lines first: [LINE_ZONES.md](LINE_ZONES.md) (372546c185), [LINE_DISCS.md](LINE_DISCS.md) (0e4ad1fe54, list of clusters changed in 485dc500a1). Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## Why the zone stays behind

- **The clock stands still inside a cluster.** By hand, and in the kick's own program: 0.0 km/s out to 5 to 9 Mpc ([clock_speed.out](clock_speed.out)). A zone belongs to a place, and the galaxy moves on.
- **New places would have to light up in front of it.** Near a cluster that costs more than the kick pays, except close to the galaxy, where its own pull works against the cluster's.
- **There the switch is too slow.** It takes 20 million years to answer. By then a galaxy 2 Mpc from the centre is 35 kpc further.
- A galaxy of 1e11 Msun has lost half its zone about 4.3 Mpc from the centre and all but the innermost part by 3.5 Mpc ([fall_paths.out](fall_paths.out)).
- Its cold dark energy, driven out while the law was on, needs billions of years to come back ([refill.out](refill.out)).

## The two numbers

| canonical / alt | program one | program two | word |
|---|---|---|---|
| **Z1**, share of a cluster with the law on (safe under 0.40) | 0.005 / 0.005 | 0.000 / 0.000 | **SAFE** |
| **Z2**, pull at the half-light radius against the same galaxy alone, dex | **-0.155 / -0.176** | **-0.147 / -0.167** | |
| Z2, errors from what is measured (+0.005 +- 0.03) | 5.3 / 6.0 | 5.1 / 5.7 | **FAIL** |
| beside, no vote: pull at 10, 20, 30 kpc, canonical | -0.22, -0.33, -0.38 | -0.22, -0.31, -0.33 | |

- **Rows** ([fall_sum.out](fall_sum.out), [second_zones.out](second_zones.out)): kick 200 and 350, lighter and heavier clusters, slower and faster falls, the harder price, no cold matter back, no strain, finer steps, orbits from the side: all FAIL, by 4.4 errors or more.
- **FRAGILE** because of one row: if the galaxy had at once as much cold matter as if the law had never been on, Z2 is 2.5 / 3.3 errors off (program two 1.4 / 2.4). My own runs say it does not come back that fast.
- **On the measured galaxies themselves** the loss is milder than in my four model galaxies, because they are denser: -0.08 / -0.10 dex, 2.7 to 3.2 / 3.2 to 3.8 errors ([galaxies.out](galaxies.out)).

## Discs in clusters

Hydrogen discs reach farther out, where the loss is largest. Change of log speed against discs far from clusters:

| canonical / alt | |
|---|---|
| forecast, zone lost, three in four really inside | -0.138 / -0.149 |
| forecast, kindest | -0.081 / -0.088 |
| **read, 52 discs in clusters with hot gas** | **+0.001 +- 0.008** (0.022 with what I allow for distances and stripped gas) |
| the same, 118 discs at 1 to 2 r200 | -0.001 +- 0.005 |
| second reading, own method, 38 discs | -0.017 +- 0.018 |

- **RULED OUT** that zones are lost and nothing takes their place: 3.8 / 4.1 errors above the kindest forecast, 6.4 / 6.9 above the plain one. **FRAGILE:** the 15 discs in the inner half cannot tell, and the second reading alone cannot either (2.4 / 2.6 above the kindest, 4.5 / 4.9 above the plain).
- With as much cold matter as if the law had never been on, the forecast is only -0.06, half of that if one in two is really inside. That cannot be told from none.
- **The first reading is void.** It had 825 discs "inside" and an error of 0.003, and looked decisive. The list of clusters I had taken over (DHC1's, from redshifts alone) is full of chance line-ups nearby; 30 of the 825 were in a real cluster. The second reading showed it. [Kept here](discs_first_void.out).
- **DHC1's own result does not hang on that fault:** 106 of its 291 galaxies lie in a cluster with hot gas, and they give +0.016 +- 0.014 dex ([galaxies_hot.out](galaxies_hot.out)). Any other page that took nearby clusters from that list should be looked at.

## What it means

- **The cure on [the clusters page](../clusters/README.md) stands for the clusters and fails for what lives in them.** Its open question, whether zones survive, is answered for this clock: they do not.
- The dilemma is general for a law tied to a *place*. Off in the cluster, and its galaxies lose it. On, and the cluster is too light again.
- **No win for ordinary halos beyond this:** a galaxy that brings its halo into a cluster keeps its speed. That is what is seen.

## The way out that is left

The 20 million years were set by hand before any of this, and nothing measured holds them.

| switch answers in | program one: Z1, Z2 | program two: Z1, Z2 |
|---|---|---|
| 20 million years, as written | 0.005, -0.155 | 0.000, -0.147 |
| 2 million | 0.41, -0.003 | 0.003, -0.059 |
| 0.2 million | 0.43, -0.003 | 0.003, -0.031 |

(canonical; alt is alike)

- **In program one** the zone then follows the galaxy. Clusters become STRAINED, just over my line of 0.40, galaxies from 10^10.5 Msun up are right at the half-light radius. Discs lose 0.08 dex with 2 million years, 0.04 with 0.2 million ([discs_rows.out](discs_rows.out)). Today's 52 discs disfavour the first and cannot tell the second from none.
- **In program two** only the innermost part follows, and the outer discs still lose half their pull.
- They differ because program one solves for the pull and program two puts it together place by place. The edge of the zone is where that matters. Program one should be the better there, but **no word without two that agree.** It is also a repair made after the failure.

## Weak spots and slips

- For a galaxy that is not alone I had to assume one more equation (point 5 of the line page). With it a cluster's outside pull weakens a galaxy even inside its own zone (-0.13 dex at 30 kpc).
- Clusters are round, smooth and do not grow while the galaxy falls. Cold matter comes back as in a lone galaxy; a real cluster would strip some of it, which makes the loss worse.
- The clusters by name are from memory of the literature. The other clusters are eRASS1's.
- I had seen 29 discs of the by-name reading (-0.028 +- 0.026) before the second list was fixed.
- Program one first had a wrong sign, caught by its known answer, mended before any row was run. One run (alt, 1e10) stopped on a flat start; mended and repeated, and the test values did not move.
- Share of the cluster: 0.44 of it comes in inside lit lumps, three crossings, from the page before.

## Files

`prep.py`, `refill.py` (lone galaxies with the law on, never on, and switched off), `fall.py test | run | sum` (program one), `second_zones.py` (program two), `clock_speed.py`, `galaxies.py [hot]`, `true_clusters.py`, `discs.py forecast | read | rows`, `second_discs.py`. Disc output: [discs.out](discs.out), [discs_rows.out](discs_rows.out), [second_discs.out](second_discs.out). Runs outside git in `_external_data/kick_zones`.
