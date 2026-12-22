# TGC1 blind repeat of A3 and C

Second program, written from the frozen criteria, DEPARTURES.md, OVL1's criteria (sections 1 to 3) and the counted-halo table. No script or output of the first program was opened. Information only; footings never pooled.

**Method.** Cut versions: Gauss-Legendre on a log grid. Range term: shooting on the central depth (RK4 in ln r, 0.05 kpc to 300 Mpc). Depth is measured from the far value (reading (a) of D1). Halo mass interpolated linearly in the table.
**Checks.** Bare point mass, closed form Int law dr = a0 r0 [asinh(2s) - (1 + sqrt(1 + 4 s^2))/(2s)], s = r/r0: agrees to 2e-15. End radii 484.3 and 1531.6 kpc (point mass). Doubling the steps moves nothing in the seventh digit; an adaptive integrator follows the same curve to 1 Mpc.

**A3**, sqrt(depth) in km/s at 5 / 8 / 20 kpc:

| M | can. range | can. e 0.008 | can. e 0.016 | alt range | alt e 0.008 | alt e 0.016 |
|---|---|---|---|---|---|---|
| 1e9 | 125/123/118 | 77/73/64 | 64/59/48 | 133/130/124 | 83/78/67 | 70/63/50 |
| 3e9 | 147/144/141 | 85/80/74 | 67/60/52 | 159/156/151 | 96/90/81 | 79/71/59 |
| 1e10 | 192/187/181 | 121/113/103 | 96/85/73 | 211/204/196 | 139/129/116 | 115/103/87 |
| 3e10 | 249/240/230 | 173/160/144 | 140/124/103 | 275/265/252 | 198/184/164 | 168/151/125 |
| 6e10 | 266/255/245 | 179/162/147 | 137/113/91 | 293/280/264 | 204/184/158 | 164/138/102 |
| 1e11 | 268/257/252 | 171/152/144 | 119/89/75 | 299/283/268 | 200/175/151 | 153/118/79 |

Kind limit about 50 km/s (50.7 with hydrogen only as n1, 49.9 with all baryons). The main limit is 13 to 29 km/s for z_t from 30 to 5 (A1 not repeated here).
**Word I would give for A: UNSTABLE** on both footings: every mass from 1e10 up is above the kind limit in all three versions, at 5, 8 and 20 kpc.

**C**, 1e10 Msun, started at 20 kpc:

| | D (1e9) | stops at | never stops beyond | word | D (1e10) | stops at | never stops beyond |
|---|---|---|---|---|---|---|---|
| can. 0.008 | 77.2 | nowhere (smallest edge depth 80.8 at 1325 kpc) | 20 kpc | RUNS AWAY | 121.2 | 20 kpc | 2228 kpc |
| can. 0.016 | 64.4 | 452 kpc | 6655 kpc | HOLDS | 96.2 | 20 kpc | 6862 kpc |
| alt 0.008 | 82.7 | 913 kpc | 2027 kpc | HOLDS | 138.6 | 20 kpc | 2748 kpc |
| alt 0.016 | 69.5 | 403 kpc | 8021 kpc | HOLDS | 115.0 | 20 kpc | 8303 kpc |

**Word I would give for C:** alt HOLDS (one of the two cells only just, 913 against the 1000 kpc line); canonical is split, RUNS AWAY at e 0.008 and HOLDS at 0.016. A radius beyond which the edge never stops exists in all four cells, because the mean gas alone keeps the law on beyond 1.6 to 7.9 Mpc.

**Unclear or doubtful in the criteria**
1. C does not say what the word is when the two values of e disagree. They do, on canonical.
2. The canonical RUNS AWAY is fragile: the edge misses stopping by 3.6 km/s in 77. A small change of halo, disc size or D flips it.
3. With the kind D the edge depth at 20 kpc is already below D, so "stops at 20 kpc" is the starting point and not a result. The edge depth then rises above D again further out (see the crossings in the .out file). So the edge has two resting places, and which one a galaxy takes depends on its history. Same for "first R from 20 kpc" in general.
4. HOLDS means stopping at 400 to 900 kpc, three to six times R200 of this galaxy (142 kpc), so thin gas far outside the galaxy is lit. HOLDS is therefore not "the rule is recovered".
5. C is at z 0 only. The mean gas density rises as (1 + z)^3, so the runaway radius shrinks fast with redshift. Not computed here, but z 0 is the kindest moment for C.
6. C uses the mean gas in the fed mass but leaves the mean cold part out of the cold pull; and it takes the ended law only, not the range term, which gives deeper wells.
7. A3's depth is asked at 5 and 20 kpc in "A3" and "smallest of these depths" does not say whether over radii too. It does not matter: all are above the limit.
