# OCL2: small star clusters along the line of sight, with Gaia DR4

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt never pooled. Written after the download and after counting stars and their quoted errors, before any DR4 speed was looked at. Committed alone.

## Why
OCL1 found small star clusters too slow for the galaxies' law, reading motions across the sky (A = 0.51 / 0.49, where 0 is Newton and 1 the law). One thing could spoil that: the member lists were made from those same motions, and may have dropped the fast stars. Speeds along the line of sight were never used for the lists. In OCL1 one loose sample of them (Gaia DR3) read 1.36 and was not explained. **If the lists hide the law, the line of sight still shows the law's full speed.**

## Data
Gaia DR4 speeds of OCL1's member stars inside the tidal radius and brighter than G 16, from ESA's public archive (`ocl2_fetch.py`): 44,354 of 44,365 stars found, 41,167 rows with a speed. Same clusters, masses, sizes, law and Newton as OCL1.

## Reading
- **Stars:** valid DR4 speed, not an orbit solution, quoted error below 1.0 km/s, goodness of fit 4 or less (steady from visit to visit), RUWE below 1.4 in both releases, not a known double, colour BP-RP 0.6 to 1.7. The bulk motion of the cluster is taken out star by star.
- **Clusters:** three such stars or more. **Main: small clusters (250 stars or fewer): 40 clusters, 295 stars.**
- **Offsets by kind of star** (five colours, giants): measured in the BIG clusters only.
- **Fit:** each cluster's mean speed free; a round heap plus a share of doubles; quoted errors allowed to grow by 1 to 2.1 times. The big clusters (51, 1,285 stars) have their say on the doubles and the errors, not on the speed of the small ones.
- **Number that decides, R:** log chance of the law's speed (A = 1) over OCL1's speed (A = 0.507 / 0.491). Above 0 favours the law, below 0 OCL1's reading.

## Reach (`ocl2_mock_random.out`)
Made-up speeds on the real stars, with everything unknown drawn at random: errors 1 to 1.7 times those quoted, in half the cases only for the bright stars; offsets up to 0.3 km/s between stars; share and recipe of doubles.
| put in | A read back, mean and scatter | R at or below -2.0 | R at or above +2.5 |
|---|---|---|---|
| the law (A = 1) | 0.97, 0.18 | 1 of 100 | 74 of 100 |
| half-way (A = 0.5) | 0.42, 0.31 | 64 of 100 | 2 of 100 |

The wider cut (errors below 2 km/s) holds four times the stars but can be fooled by uneven errors, so it is a row and not the main reading.

## Words (each footing)
- **SLOW ALONG THE LINE OF SIGHT TOO:** R at or below **-2.0** (a true law did that in 1 of 100). OCL1's word stands, and dropped fast stars are no longer a way out.
- **THE LAW'S SPEED ALONG THE LINE OF SIGHT:** R at or above **+2.5** (OCL1's speed did that in 2 of 100). **Then OCL1's word 1 is taken back to CANNOT TELL.**
- **CANNOT TELL:** anything between. OCL1's word stays as it is, with its doubt.
- Also, as in OCL1: if A here is more than 2 total errors above A across the sky in the same clusters, OCL1's word 1 goes back to CANNOT TELL.
- **Second word, the big clusters** (more than 250 stars; member lists made by the same method, and a sharper reading: scatter 0.10 to 0.15 in made-up samples). Error at least 0.15.
  - **NO DROPPED STARS SEEN:** A along the line of sight within 2 errors of A across the sky, and at least 3 errors below 1.
  - **FASTER ALONG THE LINE OF SIGHT:** more than 3 errors above A across the sky.
  - **CANNOT TELL:** anything else.
- **FRAGILE** if a row marked * has R on the other side of 0 (for the second program's width finder, which gives no R: A on the other side of 0.75).

**What it can and cannot say:** doubles, strays, offsets between stars and errors that are too small all ADD speed here. A slow reading is therefore strong. A fast one could be the law, or any of these.

## Rows
small clusters alone, without the big ones' say *; quoted errors believed; errors 1.6 times, held; 0.25 km/s of star-to-star offsets; errors below 0.5, 1.5 * and 2.0 *; no cut on steadiness; stricter cut; membership above one half; eight stars or more, five or more *; all colours; a quarter of the mass; older than 100 million years; nearer and beyond 500 pc. **The width finder of OCL1's second program** (another writer's, written before these data came) on the same stars *, with errors 1, 1.3 * and 1.6 times.

## Known before
OCL1 in full, with its DR3 line-of-sight samples: 0.34 +- 0.14 in 24 mostly big clusters; 1.36 +- 0.25 and 0.87 +- 0.22 in loose samples of small ones. DR4 holds the DR3 visits too, so this is a better look at partly the same light, not a fresh sample.

My guess, written first: R between the lines or a little below 0; A about 0.6.
