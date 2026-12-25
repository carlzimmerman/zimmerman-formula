# OCL3: do star clusters follow the galaxies' law? Clusters not read before, with Gaia DR4

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt never pooled. Written before any motion in the new catalogue was opened. Committed alone. The reading program does not exist yet.

## Why
OCL1 (today, Gaia DR3) ruled out, FRAGILE, the 2026 report (arXiv 2603.03522) that small open clusters follow the galaxies' law. Two programs read A = 0.51 and 0.50 (0 = Newton, 1 = the law). Three things were left open:
1. Gaia DR3's errors were large beside the speeds, so only clusters nearer than 1 kpc could be used.
2. Its guard against dropped fast stars did not catch a **soft** loss (the faster, the likelier dropped).
3. It was one set of 264 small clusters.

Gaia DR4 has smaller errors, and a new catalogue made from it came out on 23 December (Hunt and others, arXiv 2612.39517; CCATS 26.1, zenodo 25562149; both files match the published checksums).

## Data
- **Stars and members:** the new catalogue. Main accepted type "o", not marked split or merged.
- **Masses, tidal radius, half-star radius:** the new catalogue has none, so from Hunt and Reffert 2024, as in OCL1. Matched by name, and only if the centre lies inside the old tidal radius and the distance agrees within 20 per cent. Clusters new in DR4 have no mass and are left out.
- **Star cuts:** inside the tidal radius; plain single-star solution (`all_source_astrometry`), so DR4's known doubles are out; not marked unreliable; RUWE below 1.4; speed error below 0.15 km/s. No cut on membership probability. 20 stars or more. Nearer than 2 kpc.
- **"Small":** 250 stars or fewer in the old table, as in the claim.

**MAIN = FRESH and small:** clusters whose stars OCL1 did not read: **720 clusters, 30,355 stars**, middle distance 1.4 kpc, middle error 0.062 km/s, own pull 0.014 a0. Newton asks for 0.20 km/s, the law for 0.68 / 0.71 (`ocl3_counts.out`).
**SEEN and small:** 235 clusters OCL1 read, now with DR4 motions. Reported beside it, never pooled with it.

## Reading
OCL1's tools unchanged: the part of each motion across the cluster's own motion, bulk motion fitted in space; each cluster star by star, a round heap plus a free share of doubles (0 to 0.6), errors 1.1 times those quoted; all clusters in one fit for A, own scatter free. Changed: doubles as they look over DR4's 66 months, at 1.4 kpc.
- **Total error e**, in quadrature: clusters drawn again; masses 0.1 dex up or down; sizes the same; errors as quoted or 1.3 times; the other recipe for doubles.
- **Shape:** 90th over 50th hundredth of speed / width, its error from clusters drawn again.
- **Size slope:** slope of log speed with log size, with mass and distance held.

## Lines, from made-up clusters on the real places and errors (`ocl3_mock.out`), fresh small
| made-up | A | shape | size slope |
|---|---|---|---|
| Newton | 0.01 | 2.77 | -0.45, -0.51 |
| Newton + 0.25 km/s of other motion | 0.40, 0.42 | 2.55 | -0.22, -0.27 |
| halfway | 0.48, 0.50 | 2.49, 2.52 | -0.24, -0.31 |
| the law | 0.98, 0.99 | 2.27, 2.29 | -0.01, -0.08 |
| the law, fast stars cut sharply | 0.15 to 0.82 | 2.04 to 2.24 | -0.01 to -0.06 |
| the law, fast stars lost softly | 0.21 to 0.84 | 2.34 to 2.37 | -0.02 to -0.05 |

A law cluster that lost its fast stars can read any A. It cannot be told by A, but it differs from slow clusters in shape and in size slope. So both are asked for.

## Words (each footing)
**1. The claim, fresh small clusters**
- **RULED OUT:** A at least 3 e below 0.95, AND shape at least 3 of its errors above 2.40, AND size slope at least 2 of its errors below -0.10.
- **THE CLUSTERS FOLLOW THE LAW:** A within 2 e of 0.95, or above 0.85.
- **CANNOT TELL:** anything else.
- **FRAGILE** if in a row marked * A lies less than 2 e below 0.95.
- **Joint:** a second program, its writer blind to every number of this one, must give the same word.

**2. Were the old catalogue's speeds measuring errors?** The claim's clusters between 1.5 and 3 kpc that are in both tables: log of the new table's spread of motion over the old one's, middle value, error from clusters drawn again. Gravity cannot know which release was used.
- **YES, IN PART:** at or below -0.05, and at least 5 errors below 0.
- **NO SIGN:** within 2 errors of 0, or above.
- **CANNOT TELL:** anything else.
The new lists hold other stars, partly fainter ones, which pushes the ratio up. So YES is safe, NO SIGN is weak.

**3. Newton**
- **NOTHING EXTRA SEEN:** A within 2 e of 0.
- **SOMETHING EXTRA, OF ORDINARY SIZE:** above that, and at least 1 e below 0.7. Hidden doubles, stray stars, clusters coming apart can do it. No win for anyone.
- **CANNOT TELL:** anything else.
OCL1's line here was 0.5 and its two programs fell on either side of it. Moved to 0.7 with that known, said openly.

**4. Same clusters, new release:** A of the SEEN clusters here against OCL1's 0.507 / 0.491. **AGREES** within 0.10, else **MOVED**. It tests the release and the member lists, not gravity.

No word on MOND with its outside effect, as in OCL1.

## Rows (fresh small unless said)
errors below 0.05*, 0.10*; nearer and beyond 1.4 kpc*; older than 100 million years*; younger than 30; a quarter of the mass*; half the mass; no doubles in the fit; part along the motion; membership above one half*; brighter and fainter half of the stars*; compact and wide half; inner and outer half of the stars; RUWE below 1.15; more than 250 stars; all distances to 3 kpc. Also the share of clusters each 3 errors too slow for the law, and the slopes with mass (law 0.25, Newton 0.50) and distance (gravity 0).

## Weak points, known now
- **Fresh clusters, not a fresh method:** same telescope, same cluster finder's author, same old masses, same tools as OCL1.
- **Bright stars only:** at these distances small errors mean stars heavier than the Sun, which may move slower than the rest in old clusters. The rows by brightness and age are there for that.
- **Old masses** for far clusters lean more on stars too faint to see. The rows with less mass are there for that; more mass only makes the law ask for more.
- **Speeds along the line of sight** are the best check on dropped stars. That is OCL2's work, run in another session; its result is to be read beside this one, not used here.

## Known before, said openly
- OCL1's whole result, so word 1 can be guessed. OCL1 also saw the old table's speeds out to 3 kpc rise with distance (slope about 0.2), which bears on word 2.
- From the new catalogue: names, places, distances, sizes, counts, quoted errors and quality marks only. No motion, no spread of motion, no line-of-sight speed.

My guess, written first: 1. RULED OUT, FRAGILE, A about 0.5; 2. YES, IN PART; 3. SOMETHING EXTRA, OF ORDINARY SIZE; 4. AGREES.
