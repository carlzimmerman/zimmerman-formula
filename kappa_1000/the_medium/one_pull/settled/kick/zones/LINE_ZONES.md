# Do galaxies keep their settled zones when they fall into a cluster? Rule and lines, written before the runs (26 December 2026)

**Question.** With a kick of 300 km/s [measured clusters come out right](../clusters/README.md), because the law stays off in them. But my lumps were smooth. Real clusters are built of galaxies that have the law on. If their zones come along and stay on, the clusters may be too light again: up to a share of 0.40 to 0.48 of the cluster is allowed at 2 errors, 0.64 at 3.

## What the clock does, by hand

1. **The clock stands still in a cluster.** A resting place neither opens nor closes. A flow that comes from one potential, neither opens nor closes and is at rest at the edge is at rest everywhere. The clock rests out to where matter turns round: 5 to 10 Mpc in my runs, against 2 to 2.6 Mpc for the cluster's settled edge.
2. **So a zone belongs to a place, not to a galaxy.** A galaxy starts to fall at rest beside its clock, then moves through it. It leaves its zone behind and keeps the law only if new places light up in front of it.
3. **Lighting has a price.** A place goes on if eps f(T) > A.g_c - g_c^2/2 (A the whole pull there, g_c the cold pull, of galaxy and cluster together; for one round lump this is the price of [the kick's page](../LINE_KICK.md)). Far from any galaxy a kick of 300 pays up to a cold pull of 0.068 a0. A cluster of 1e15 Msun passes that 4 to 7 Mpc out. A cluster that is too heavy to light itself is too heavy for the outer zones of galaxies too.
4. **But close to a galaxy the front side can light.** There the galaxy's own pull points against the cluster's, and A.g_c is below zero. So the inner part may keep the law. How much must be computed.
5. **Not round, so one more assumption:** at rest there is one potential, div[mu(A/a) A] = div[g_b + (1 - c) g_c], mu = x/(1 + x), a the strength of the law and c the share of the cold pull that is counted there. For one round lump it is exactly the equation of the runs before.
6. **Cold dark energy comes back slowly** ([refill.out](refill.out)). With the law on it has drifted out. Two billion years after the law goes off a galaxy of 1e11 Msun has cold matter worth 0.2 of its ordinary mass inside 30 kpc, against 1.4 in a galaxy that never had the law. A galaxy that loses the law is then close to its ordinary matter alone.

## The runs

A galaxy (1e10, 10^10.5, 1e11, 10^11.5 Msun, profile from the kick's program, stars as a compact ball with half-light radius 2.5, 3.5, 6.5, 12.5 kpc) starts at rest at 5 Mpc and falls straight into a cluster (10^14.25 Msun of ordinary matter, about 1.1e15 in all). Clock elements stream past; each carries its own switch: on stays on while the clock rests, 20 million years to answer. Kick 300. Cold matter falls back from when half the zone is gone. Both footings.

## Lines (canonical and alt, never pooled)

| | number | word |
|---|---|---|
| **Z1, the cluster** | phi: share of the cluster's settled zone with the law on. 0.44 (the share that comes in inside such lumps) times the volume a galaxy has on inside the cluster's edge, trail behind it included, three crossings, over the volume of its zone. The worst of the four masses | **SAFE** under 0.40, **STRAINED** to 0.64, **NOT SAFE** above |
| **Z2, the galaxies in it** | change of the pull at the half-light radius against the same galaxy alone, dex, mean of 10^10.5, 1e11, 10^11.5, from 2 to 1 Mpc from the centre. Measured: cluster galaxies less lone ones +0.011 +- 0.009 and +0.000 +- 0.012 ([DHC1](../../../../../../closure_2026_12_24/DHC1_denser_halos_in_clusters/RESULT.md), 291 and 196 galaxies). Error 0.03 in all | **PASS** within 2 errors of +0.005, **STRAINED** to 3, **FAIL** beyond |

- **THE CURE HOLDS:** Z1 SAFE, Z2 PASS. **IT COSTS THE GALAXIES:** Z1 SAFE, Z2 FAIL. **THE CURE FAILS:** Z1 NOT SAFE. Otherwise STRAINED.
- If the law were lost altogether Z2 would read about -0.15, so the line can fail.
- **FRAGILE** if a row changes the word: kick 200 and 350; clusters of 1e14 and 10^14.5; speeds 0.7 and 1.4 times; the harder price 2 A.g_c; no cold matter back; as much as if the law had never been; no switch for strain.
- **Told beside, no vote:** speeds at 10, 20, 30 kpc; the zone carried along (what my worry was).
- **Two programs** before any good word. The second follows single clock elements in three dimensions, with orbits from the side, and puts the pull together place by place instead of solving for it.

**Not blind:** DHC1's number, and that a full loss would clash with it.

**Expected:** Z1 SAFE 0.9. Z2 PASS 0.45, STRAINED 0.15, FAIL 0.4.

Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.
