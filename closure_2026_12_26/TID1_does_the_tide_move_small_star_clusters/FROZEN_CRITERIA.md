# TID1: does the Galaxy's tide rule small star clusters? Part 1, the stream

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt never pooled. Written before any slope of speed with place inside a real cluster was read. Committed alone.

## Why
Small star clusters move at about 0.28 km/s where plain Newton asks for 0.16 (our OCL1, OCL3 and the paper made from them). The galaxies' law asks for 0.6 and is ruled out there, FRAGILE. What moves them instead was left open. All three set Newton **alone** beside the law. None of them put in the Galaxy's tide.

The Galaxy pulls the near side of a cluster harder than the far side. That opens two doors, on the line that runs from the Galaxy's centre through the cluster, where its own pull no longer wins. Stars stream out along that line. They do not stream out across it, nor out of the disc.

Where the doors stand depends on how strongly a cluster holds its stars. For 250 suns: **8.6 pc from its middle with plain Newton, 33 pc with the galaxies' law** (no outside pull). So inside the catalogue's tidal radius, which is Newton's:
- **plain Newton:** a stream, in one direction that we know beforehand;
- **the law:** none.

A direction is hard to fake. Hidden doubles, measuring errors and stray stars blur a slope, but they do not know where the Galaxy's centre is. A slope of proper motion with angle does not depend on the distance either.

## Data
As in OCL3: stars and members of CCATS 26.1 (Gaia DR4, arXiv 2612.39517), masses, tidal radii, half-star radii and ages of Hunt and Reffert 2024, matched by OCL3's rules. Stars: inside the tidal radius, plain single-star solution, RUWE below 1.4, speed error below 0.15 km/s; 20 or more. Mean motion and line-of-sight speed of each cluster from CCATS.

**MAIN:** all clusters over 100 million years old and nearer than 2 kpc, small and big, read before by OCL1 or not: **664 clusters**, in the middle 1.24 kpc away, 343 suns, 216 million years old, half-star radius 0.32 of the tidal radius. No lane here has read this measure for any of them.

## What Newton and the tide ask (`tid1_nbody.py`, no real star in it)
168 made-up clusters, every star pulls every star, in a frame that turns with the cluster (x away from the Galaxy's centre, y along its turning): x'' = pull + 2 W y' + 4 A W x, y'' = pull - 2 W x', z'' = pull - n^2 z, with A = 15.3, B = -11.9, W = A - B km/s per kpc, n^2 from 0.1 suns per pc^3. Born with 150 to 1600 stars, half their mass inside 0.15 to 0.6 of the tidal radius, speeds 1 to 1.5 times those of balance, no spin; followed for 587 million years. Known answers: a lone star keeps to the exact path to 0.0001 pc, a star at the door stays there, energy is kept to 0.0005.

Each real cluster is laid beside up to 60 made-up ones of the same size over tidal radius (12 per cent), mass (factor 1.8) and age (factor 1.6), brought to its scale, seen from its side, with its own motion in space. The same for the law: 80 made-up clusters (`tid1_law.py`) whose stars feel the round pull g of all others with g^2/(a0+g) = g_Newton, in the same tide.

## The measure
For each cluster: places s (pc) and speeds v (km/s) along Galactic l and b, its own motion in space taken out star by star, then v = c + G s, a fit that gives no weight to stars beyond 4 widths. Used: the slope of the l speed with l place and of the b speed with b place. All clusters together:

**slope = F x (asked stream) + H x (asked stretch) + growth**

- **stream F:** the slopes of the made-up clusters with their own motion set to zero. 1 = as Newton and the tide ask, 0 = none.
- **stretch H:** the rest. A cluster stretched by the tide has its far stars on one side, and those seem to move slower. Also 1 or 0.
- **growth:** the same in every direction, free. So clusters that simply swell or shrink cannot make F.

d = error from clusters drawn again. e = total error: d, sizes and masses wrong by 0.1 dex, four other choices of births, another draw.

**Axis, without any made-up stream:** l slopes = growth + H term + P cos 2f + Q sin 2f, f the angle between the l direction and the line to the Galaxy's centre. P and Q give the axis along which the stars stream out.

## Known answers (`tid1_flow_known.out`): whole made-up skies, real places, star numbers and errors, doubles by another recipe
| made-up | F | H |
|---|---|---|
| Newton and the tide, 8 skies | 0.81 to 0.99, mean 0.91 | 0.79 to 1.17, mean 0.94 |
| the law and the tide, 5 skies | -0.31 to +0.16, mean -0.05 | -0.21 to +0.21 |
| round clusters without a tide, 2 | -0.05, -0.06 | -0.04, -0.02 |
| tide, all clusters swelling, 1 | 0.83 | 0.81 |
| tide, each cluster with a spin of its own, 1 | 0.90 | 1.07 |
| tide, fast stars missing from the lists, 2 | 0.54, 0.77 | 0.78, 0.68 |
| tide, every sixth star a stray, 2 | 0.79, 0.82 | 0.71, 0.76 |

The reading program, run on two tide skies: axis +2 +- 4 and +2 +- 3 degrees where +3 and +2 are asked; P 6.1 +- 0.8 and 7.3 +- 0.9.

## Words
**1. The stream**
- **SEEN:** F at least 4 d above 0, AND above every one of 400 skies in which each cluster is given another one's asked pattern, AND the axis within 3 of its errors of the asked one.
- **SEEN, AT NEWTON'S STRENGTH:** SEEN, and F between 0.55 and 1.45.
- **NOT SEEN:** F at most 2 d, and at least 4 d below 0.9.
- **CANNOT TELL:** anything else.

**2. The galaxies' law inside star clusters, no outside pull**
- **RULED OUT BY THE STREAM:** word 1 is SEEN and F is at least 0.55 (three times the scatter of the law's own made-up skies).
- **HOLDS UP HERE, NEWTON DOES NOT:** word 1 is NOT SEEN.
- **CANNOT TELL:** anything else.

**FRAGILE** if in a row marked * F lies less than 2 of its errors above 0 (for SEEN), or more than 3 of its errors from the main F.
**Joint:** a second program, its writer blind to every number read here, with its own made-up clusters, must give the same word.

## Rows
Read before by OCL1 or not*; up to and over 250 stars*; nearer and beyond 1.2 kpc*; size under and over 0.33 of the tidal radius*; over 250 million years*; l slope less b slope only*; l slopes only*; without the 20 weightiest clusters*; errors below 0.10*; RUWE below 1.15*; membership above one half*; one strength for both; cross slopes only (l speed with b place and the reverse); 30 to 100 and under 30 million years; 2 to 3 kpc; line-of-sight speed from 10 stars or more; stars inside 0.7 tidal radii.

## Weak points, known now
- **The strength hangs on the size.** Sizes wrong by 0.1 dex move F by about -0.2 or +0.1. That does not matter for 0 against 1, it does for "at Newton's strength".
- **The law with an outside pull** (the usual form of MOND) nearly gives Newton back in here, with doors 5 to 15 per cent farther out. This test cannot tell it from Newton. Our own OPD1 saw no outside pull in 10,728 discs.
- **The law's clusters** were made with a smooth round pull, not star by star.
- **Same member lists** as OCL3. Lists that lost their fast stars lower F.
- **Young clusters** may swell more along the disc than out of it for other reasons. So they are rows only.

## Known before, said openly
- OCL1, OCL3 and the paper in full: widths, their growth with mass and size, no direction in any of them. OCL3's second program took "growth and turning" out of each cluster and the width fell; it gave no direction and no slope.
- Opened for this page: places, sizes, masses, ages, star numbers, errors, and each cluster's own mean motion and line-of-sight speed. No motion of a star inside a cluster.
- That single near clusters are stretched and have tails is well known. For the Hyades a stream along the line to the Galaxy's centre has been read (Oh and Evans, arXiv 2007.02969). I found nobody who has read it over many clusters (two searches, no proof).
- Whether the widths fit too is part 2, with its own page. Most of that answer can be guessed from numbers on record.
