# OCL3 RESULT: with Gaia DR4, small star clusters again move far below the galaxies' law, but by our own rules the law is not ruled out here: CANNOT TELL

> **26 December 2026.** What moved these stars faster than Newton's plain formula was left open here. Newton computed star by star, with hidden doubles and the Galaxy's tide, accounts for it in a weak test, and the stars leave along the line to the Galaxy's centre ([TID1](../../closure_2026_12_26/TID1_does_the_tide_move_small_star_clusters/RESULT.md)). No word here changes.

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first. Second program: `second_program/REPORT.md`, its lines written before it opened a motion.

## Joint words (the same on both footings, the same in both programs)
| | word |
|---|---|
| **1. The claim** (small clusters follow the law), fresh clusters | **CANNOT TELL** |
| **2. Did the old catalogue's speeds hold measuring errors?** | **YES, IN PART** |
| **3. Newton** | **SOMETHING EXTRA, OF ORDINARY SIZE** |
| **4. OCL1's clusters, new release** | **AGREES** (first program by a hair: 0.095 / 0.093 against a line of 0.10) |

## Numbers (A: 0 = Newton, 1 = the law; the line is 0.95)
| canonical / alt | first program | second program |
|---|---|---|
| FRESH small clusters | 709 | 723 |
| **A** | **0.310 / 0.299** | **0.415 / 0.393** |
| total error e | 0.111 / 0.109 | 0.098 / 0.097 |
| e below the line | 5.7 / 6.0 | 5.5 / 5.7 |
| shape (guard: 3 errors above 2.40) | 2.72 +- 0.03, passes | 2.83 +- 0.03, passes |
| **slope with size (guard: 2 errors below -0.10)** | **-0.15 +- 0.06, fails** | **-0.09 +- 0.05, fails** |
| weakest starred row, a quarter of the mass: e below the line | 2.3 / 2.6 | 3.2 / 3.6 |
| SEEN small clusters, A | 0.412 / 0.398 | 0.486 / 0.469 |

Middle speeds, first program: read 0.27 km/s, law 0.68 / 0.71, Newton 0.21. (709 of the 720 clusters keep 20 stars once those beyond 1.5 km/s are left out, as in OCL1.)

**Word 2:** the same clusters at 1.5 to 3 kpc have 0.61 times the old spread (log -0.218 +- 0.003, both programs). My rules said YES is safe. It is less safe than that: the member lists changed too, and tighter lists would also shrink it.

## Why not RULED OUT
A alone would say it. We also asked for two guards against lists that dropped the fast stars, and one fails in both programs. The rule was fixed before the reading, so the word stands.

**Were the fast stars dropped? Counted, after the reading** (`AFTER_1_missing_stars.md`, its lines written before the count): a law hidden by lost stars needs about 5 unlisted stars at the cluster's place, distance and motion for each listed one; about 2 with a quarter of the mass. Gaia DR4 shows **0.08 +- 0.01**. Control 0.004. **THE MISSING STARS ARE NOT THERE.** One program only; 145 of the 150 clusters (five wide near ones timed out). It cannot change word 1, but it answers the question the failed guard stood for.

## What is not explained
- **The flat slope with size.** Clusters between Newton and the law should show about -0.23 to -0.36. Listed sizes wrong by 0.10 dex would bring that to about -0.17 in my test (`ocl3_after_slope.out`), only to -0.21 in the second program's, whose own sizes give 0.00. The slope with mass (+0.19, +0.18) also looks more like the law's 0.25 than Newton's 0.50. **So the size of the speeds speaks against the law, their pattern does not.**
- **SEEN reads RULED OUT in both programs.** The second writer found that its size slope comes from the young clusters. Not to be leaned on alone.

## The extra goes with age (after the fact)
Second program: A 0.79 under 30 million years, 0.46, 0.30, then 0.21 over 300 million. With ordered motion inside the clusters taken out: 0.55 falling to 0.08. First program: 0.56 under 30 million, 0.23 over 100 million. Neither the law nor Newton in settled clusters knows an age; young clusters still settling or coming apart do. **Clusters over 250 stars read 0.02 (first) and 0.17 (second).** The extra need not be new gravity. No win for anyone.

## What it means
- With OCL1 (RULED OUT, FRAGILE) this is a second set of clusters, none read before, that moves far too slowly for the galaxies' law. It does not lift OCL1's FRAGILE and is not a second RULED OUT.
- It fits form B and ordinary gravity alike, and chooses neither. No word on MOND with its outside effect.

## Weak points
- Same telescope, same catalogue author, same old masses as OCL1. The masses make most of e.
- The two programs differ by 0.1 in A, about one e. In the first, the rows by brightness and by place in the cluster keep only the richer clusters, so they read lower; the second splits each cluster and finds no difference.
- **The second writer was not fully blind:** a memory index shown at its start said OCL1 and OCL2 had found clusters slow. It saw no number of OCL3.
- My guard was weak: my made-up clusters had perfectly known sizes.
- **Slips.** The page for the second writer printed pi G M/(96 R); right is pi G M/(32 R). Both programs used the right one (0.1678 km/s). The first version of `ocl3_after_slope.py` was wrong and was replaced. A memory fault in the made-up-motion part of the reading program was mended before the real reading; the control was rerun.
- My guess was RULED OUT, FRAGILE, A about 0.5: wrong.

## Note, 25 December, after the last review of the paper
The frozen page says that the new catalogue has no half-star radius. That is wrong: it lists one (`radius_50_pc`). It has no masses and no tidal radius. The second writer measured sizes from the new member lists: the slope with size is then 0.00 +- 0.04, further from Newton. No word changes: the answer was and is CANNOT TELL.
