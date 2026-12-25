# OCL1: do star clusters follow the galaxies' law?

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt never pooled. Written before any speed was read by this program. Committed alone.

## Why
Inside an open star cluster the pull is about a hundredth of a0, as weak as at the edge of a small galaxy. Huisjes and Hernandez (March 2026, arXiv 2603.03522) say that about 90 per cent of 3,618 clusters follow the galaxies' law, with no weakening by the Milky Way's own pull. If so, the law belongs to gravity itself:
- form B is wrong (it has plain Newton in star clusters: screened below L*; the calm-charge form has nothing there to settle);
- halos of any kind are wrong for clusters;
- MOND is wrong as written, since its outside effect should bring them close to Newton.

They took the catalogue's spreads of motion as they are, with measuring errors and double stars in, and say Gaia DR4 may be needed. The same catalogue (Hunt and Reffert 2024) is on our disk star by star for 401 clusters nearer than 1 kpc.

## The point of the test
The law's speed goes with the fourth root of the mass, so wrong star masses can hardly save it. **Double stars, stray stars, expansion, tides and measuring errors can only add speed. A cluster that is too slow for the law is a strike against it.** The one thing that takes speed away is a member list that has dropped its fast stars. That has its own two checks.

## Reading
- **Stars:** every listed member inside the cluster's own tidal radius, RUWE below 1.4, not a known double, speed error below 0.15 km/s. No cut on membership probability, since that trims fast stars.
- **Speed:** the part of each motion across the cluster's own motion on the sky; the bulk motion fitted in space.
- **Clusters:** 20 stars or more. **Main: the small ones (250 stars or fewer), the group the claim is about:** 267 clusters, 15,351 stars. Middle own pull 0.014 a0. Law 0.60 / 0.62 km/s, Newton 0.16.
- **Width of each cluster:** star by star, a round heap plus a free share (0 to 0.6) of doubles with the motion they should show. Errors 1.1 times those quoted.
- **Strength A:** log speed = Newton + A x (law - Newton), all clusters in one fit, own scatter free. **0 = Newton, 1 = the claim.** Law and Newton for a whole cluster, half its stars inside the listed radius, listed mass (light of the stars seen plus those too faint). The law without any outside effect, as claimed.
- **Total error e:** clusters drawn again; masses and sizes 0.1 dex up or down; errors as quoted or 1.3 times; another recipe for doubles; in quadrature.

Made-up clusters, doubles by another recipe (`ocl1_mock.out`): a true law reads 0.97 to 0.99, true Newton 0.00, Newton plus 0.2 km/s of anything else 0.36 to 0.38. The whole program was also run on made-up motions.

**Shape** (90th over 50th hundredth of speed / width): round heap with doubles 2.35 to 3.2. A law cluster whose fast stars were dropped reads low AND boxy: 2.01 to 2.11 when trimmed so hard that A falls to 0.2 to 0.55; at most 2.27 for any trimming that lowers A to 0.8.

## Words (each footing)
**1. The claim, for the small clusters**
- **RULED OUT:** A at least 3 e below 0.95, AND shape at least 3 of its errors above 2.30.
- **THE CLUSTERS FOLLOW THE LAW:** A within 2 e of 0.95, or above 0.85.
- **CANNOT TELL:** anything else.
- **FRAGILE** if in a row marked * A lies less than 2 e below 0.95.
- **Joint:** a second program with its own width finder, its own doubles and its own speeds for law and Newton, whose writer sees no number of this one, must give the same word.

**2. The claim's own table** (3,254 small clusters to 3 kpc): slope of the table's log speed with log distance, mass and size held. Gravity cannot know how far off a cluster is.
- **THE TABLE'S SPEEDS CARRY MEASURING ERRORS:** slope at least 0.2 and at least 5 errors.
- **NO SIGN OF THEM:** within 2 errors of 0, or negative.
- **PARTLY:** anything else.

**3. Newton** (what form B asks for)
- **NOTHING EXTRA SEEN:** A within 2 e of 0.
- **SOMETHING EXTRA, OF ORDINARY SIZE:** A above that, below 0.5. Hidden doubles, stray stars or a cluster coming apart can do it. No win for anyone.
- **CANNOT TELL:** anything else.

No word on MOND with its outside effect: 1.27 / 1.34 in pull is A of about 0.1, below what star masses allow us to see (September's reading said so too).

**Side check on dropped stars:** speeds along the line of sight, never used for the member lists: 24 clusters, 388 stars. If A there is more than 2 errors above A across the sky in the same clusters, word 1 becomes CANNOT TELL.

## Rows
all clusters*; more than 250 stars; older than 100 million years*; younger than 30; nearer and beyond 500 pc*; a quarter of the mass*; half the mass; no doubles in the fit; part along the motion; compact half; membership above one half* and 0.8; errors below 0.1 km/s*, up to 0.25; RUWE below 1.15; brighter and fainter than G 14 (fainter*); inner and outer half of the stars. Also: share of clusters each 3 errors too slow for the law, and slopes with mass (law 0.25, Newton 0.50) and size (0, -0.50).

## Known before, said openly
- **September** (`hunt_2026/k_cross-scale_opencluster.py`) read the same files, with doubles left in and stars beyond 3 spreads dropped: middle speed 0.386 km/s in 392 clusters of 235 suns; dynamical mass 3.7 times the stars'; with a constant extra motion of 0.22 km/s, 0.74 +- 0.05 of the stars' mass. It called the law without outside effect excluded. New here: the claim's own small clusters, doubles star by star, the check on dropped stars, the claim's own table against distance, a second program.
- So the outcome of word 1 can be guessed.

My guess, written first: the claim RULED OUT with A about +0.4; the table's speeds rise with distance by about 0.3; SOMETHING EXTRA, OF ORDINARY SIZE.
