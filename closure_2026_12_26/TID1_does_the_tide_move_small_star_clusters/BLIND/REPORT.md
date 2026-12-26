# TID1, the blind second program

Information only. Written without opening any file of the first program, its data, the OCL folders or the commit log. (Seen by accident: the file names of the first program in the folder above, and the titles of recent commits and an index of old results in the opening text I was given. They hold no result of TID1. They do hold OCL1's word.)

## The answer
**The stream is there.** F = +1.30 +- 0.14 (0 = none, 1 = as my made-up clusters ask), 9 errors above 0, above all 400 reshuffled skies, along the line to the Galaxy's centre.
- Word 1: **SEEN, AT NEWTON'S STRENGTH** by the letter. "SEEN" is solid. "At Newton's strength" is not (see "Strength").
- Word 2: **RULED OUT BY THE STREAM** (the galaxies' law inside star clusters, no outside pull).
- **NOT FRAGILE** in the 10 starred rows I could do. The starred row "read before by OCL1" is NOT DONE: its list lies in a folder I may not open.

## What I did
- `sample.py`: 665 clusters in MAIN (page: 664), middle 1.24 kpc, 343 suns, 216 Myr, size 0.32, 52 stars used.
- `nb.c`, `nb.py`: star by star, stars of 0.15 to 2.5 suns, softening 0.01 tidal radii, exact epicycle drift between kicks by the stars' own pull. Lone star against the written-out epicycle: miss 2e-11 tidal radii. Jacobi energy kept to 0.0001 (of about 1).
- Library: 126 clusters of 200 to 1600 stars, 600 Myr, half born without spin, half turning with the frame. A second one of 69 with other births, only for the made-up skies. 36 under the law (round pull).
- Asked slopes: mean of 80 made-up clusters each, drawn by likeness in size (12 per cent), mass (1.8), age (1.6), seen in the brighter 40 per cent of their stars.
- One cluster: straight line in l and b for both speeds, one weight per star, bisquare, none beyond 4 widths; error from the stars' own scatter.
- All together: l-l and b-b slopes against F, H and one common growth; scatter between clusters and a growth of each cluster's own are fitted; far-out clusters get less weight; errors from 400 redraws.

## Known answers (`OUT_known.txt`), before any proper motion was opened
| made-up sky | F | H |
|---|---|---|
| tide, 4 | 0.71, 0.84, 0.83, 0.85 | 0.94, 0.76, 0.70, 0.90 |
| tide, 15 in 100 strays, 2 | 0.81, 0.73 | 0.98, 0.74 |
| round, no tide, 3 | -0.03, -0.05, +0.15 | -0.01, +0.03, +0.19 |
| the law and the tide, 3 | -0.33, -0.29, +0.20 | -0.30, -0.10, +0.12 |

**Changed after a first try, before the real sky:** the first tide skies gave F 0.53 to 0.68. Their clusters were about 12 per cent smaller than the real ones, and 30 made-up clusters per real one left noise in the asked slopes. I added 24 wide clusters to the second library and went from 30 to 80. The first try is kept (`OUT_known_first_version.txt`, `OUT_diag.txt`). Then the programs were frozen (`FROZEN_PROGRAMS.txt`), and the real sky was read once.

## The real sky (`OUT_read.txt`)
| | |
|---|---|
| F | +1.30, d 0.14, total error e 0.24 |
| H | +1.43 +- 0.22 |
| growth | +3.0 +- 0.7 km/s per kpc (clusters swell a little) |
| 400 reshuffled skies | mean +0.11, scatter 0.13, highest +0.44 |
| axis | P +9.4 +- 1.0, Q +2.8 +- 1.0: +8 +- 3 degrees. Asked: P 5.9, Q 2.5: +11 |

| row | clusters | F | H |
|---|---|---|---|
| read before by OCL1 or not* | | not done | |
| up to 250 stars* | 524 | 1.12 +- 0.19 | 1.10 +- 0.25 |
| over 250 stars* | 141 | 1.26 +- 0.18 | 1.51 +- 0.30 |
| nearer than 1.2 kpc* | 317 | 1.33 +- 0.19 | 1.53 +- 0.26 |
| beyond 1.2 kpc* | 348 | 1.08 +- 0.21 | 0.86 +- 0.31 |
| size under 0.33* | 346 | 1.06 +- 0.18 | 1.01 +- 0.18 |
| size over 0.33* | 319 | 1.25 +- 0.23 | 1.54 +- 0.35 |
| over 250 Myr* | 280 | 1.44 +- 0.19 | 1.53 +- 0.30 |
| l less b slope only* | 665 | 1.16 +- 0.22 | 1.18 +- 0.28 |
| l slopes only* | 665 | 1.42 +- 0.14 | 1.31 +- 0.18 |
| without the 20 weightiest* | 645 | 1.32 +- 0.17 | 1.45 +- 0.26 |
| errors below 0.10* | 558 | 1.37 +- 0.16 | 1.50 +- 0.24 |
| RUWE below 1.15* | 665 | 1.30 +- 0.15 | 1.43 +- 0.22 |
| membership above one half* | 645 | 1.27 +- 0.15 | 1.45 +- 0.22 |
| one strength for both | 665 | 1.36 +- 0.17 | same |
| cross slopes only | 665 | 0.98 +- 0.26 | 1.12 +- 0.31 |
| 30 to 100 Myr | 262 | 0.65 +- 0.32 | -0.03 +- 0.30 |
| under 30 Myr | 231 | 1.50 +- 0.74 | 0.08 +- 0.69 (growth +67 +- 6) |
| 2 to 3 kpc | 271 | 1.31 +- 0.49 | 0.67 +- 0.71 |
| line-of-sight speed from 10 stars or more | 588 | 1.28 +- 0.15 | 1.43 +- 0.26 |
| inside 0.7 tidal radii | 596 | 1.21 +- 0.16 | 1.12 +- 0.17 |

b slopes alone say nothing about F (0.0 +- 0.8): the asked stream there is small. The l slopes carry F.

## Strength
- My own made-up tide reads 0.81 on this scale, not 1. So the real stream is about 1.6 times my model's, not 1.3.
- Births move it: F is 1.16 (made-up clusters turning with the frame), 1.46 (no spin), 1.46 (slow births), 1.25 (fast births). Two of these pass the page's upper line of 1.45, and F itself is only one d below that line.
- So: right direction, right order of size, likely stronger than my models. I would not lean on "at Newton's strength".

## Attacks (`OUT_attacks.txt`)
1. **Gaia errors that go with place.** A free stretch along and across the ecliptic: F 1.18 +- 0.16; that term itself is +3.0 +- 1.3, so a little may be there. No eighth of the sky carries the result (F 1.16 to 1.35 without each). Bright and faint stars agree (1.33, 1.29).
2. **Wrong line-of-sight speed.** All speeds 5 km/s off: F 1.19. Scattered by 5: 1.16. Not used at all: 1.26. F holds; H and growth move (H 1.01 to 2.06).
3. **Strays and the finder.** Disc stars shear, but along 45 degrees to the line, so they would show in Q, not P. A free term for them: F 1.32, term -0.5 +- 1.1. Made-up round clusters with 15 in 100 such strays: see the last lines of the output, F near 0. Dropping stars beyond 1.0 or 0.6 km/s from the middle: F 1.05, 1.02; H falls to 0.78, 0.59. So the fast stars carry a part of the strength, not the stream itself.
4. **Swelling.** l and b each with its own growth: F 1.39 +- 0.15.

Not tested: the finder itself run on made-up skies; clusters that are not bound at all; the law with an outside pull (the page says this test cannot tell it from Newton).

## On the rules page
- **"1" is soft.** It depends on births and on how well sizes match. The page's own tide skies read 0.91, mine 0.81. The window 0.55 to 1.45 should be set around what the made-up tide reads, with e, not d.
- **"Three times the scatter of the law's own skies" = 0.55** is the first program's scatter. Mine is about 0.3 (three skies), so the line would be near 0.9. F passes that too, by 3 d.
- **Growth** is called "free" but not whether for all clusters together or each alone. I took a common one plus a fitted scatter; the row "l less b" is the other case and agrees.
- **The asked axis** hangs on births: the page asks +2 or +3 degrees, my models +11. The angle's sense and the plane it is measured in are not defined. I used the angle in the Galaxy's plane from "away from the centre" toward "along the turning". My reading (+8 +- 3) is within 3 errors of both.
- **"Up to 250 stars"** does not say which count. I used NJ of the 2024 list.
- **What SEEN means for word 2:** it rules out clusters held as tightly as the law without outside pull asks. It does not single out Newton.
- The FRAGILE rule has no test for the second half of word 1. "At Newton's strength" can hang on a hair and still read NOT FRAGILE.

## Asked for afterwards (2026-12-26, after the reading; no word rests on it)
**1. Two more splits** (`after_splits.py`, `OUT_after_splits.txt`). Real sky:

| half | clusters | F | H | growth |
|---|---|---|---|---|
| read before by OCL1* | 171 | 1.53 +- 0.19 | 1.64 +- 0.25 | 2.7 +- 1.0 |
| not read before* | 494 | 0.93 +- 0.18 | 0.77 +- 0.31 | 3.3 +- 0.9 |
| stands out 15 or more | 334 | 1.42 +- 0.17 | 1.54 +- 0.25 | 2.0 +- 0.7 |
| stands out below 15 | 331 | 0.87 +- 0.24 | 0.88 +- 0.32 | 5.5 +- 1.4 |

First half less second half in F:

| sky | read before | stands out |
|---|---|---|
| real | +0.60 +- 0.26 | +0.55 +- 0.30 |
| made-up tide 1 | +0.10 +- 0.20 | +0.13 +- 0.24 |
| made-up tide 2 | -0.02 +- 0.21 | +0.13 +- 0.21 |
| made-up tide 3 | +0.07 +- 0.20 | -0.03 +- 0.19 |
| made-up tide 4 | +0.06 +- 0.22 | -0.48 +- 0.24 |

(F, H and growth of every made-up half are in the output.) The read-before row makes **neither word FRAGILE**: F is 8.3 and 5.1 of its errors above 0, and 1.2 and 2.0 of its errors from the main F. All ten starred rows and this one are now done: NOT FRAGILE. The halves do differ by 2.3 errors, more than in any of the four made-up skies for that split. For "stands out" chance alone gave 0.48 once. The two splits likely share many clusters, so they are not two separate hints. The clusters nobody here had read give F 0.93, near what my made-up tide reads (0.81).

**2. Speeds of made-up clusters over Newton's plain formula** (`after_speeds.py`, `OUT_after_speeds.txt`). Middle of log10(ratio of speeds), with the tide, 100 to 600 Myr; in brackets clusters-at-an-age / births. The same birth at many ages is not many clusters.

| size | 60 to 120 suns | 120 to 240 | 240 to 480 | 480 to 1000 |
|---|---|---|---|---|
| 0.15 to 0.22 | +0.062 (222/32) | +0.049 (391/32) | +0.034 (449/28) | +0.035 (51/5) |
| 0.22 to 0.30 | +0.066 (333/35) | +0.058 (288/34) | +0.051 (398/28) | +0.049 (77/11) |
| 0.30 to 0.40 | +0.074 (93/21) | +0.082 (169/22) | +0.075 (172/17) | +0.068 (22/3) |
| 0.40 to 0.60 | +0.143 (54/15) | +0.119 (53/15) | +0.119 (21/6) | none |

So speeds are 8 to 39 per cent above the plain formula, more in wide clusters.

Without any tide, 14 births, 100 to 300 Myr: +0.021 (70/9), +0.026 (55/10), +0.003 (17/2), +0.098 (3/1) in the four sizes, all masses. Same birth, same age: with the tide +0.018 higher in the middle (16 to 84 in 100: +0.003 to +0.054). So the plain formula is already short by about 0.02 without a tide, and the tide adds about 0.02 to 0.05 in compact clusters. **How much it adds in wide ones (over 0.30) I cannot say:** hardly any tide-free cluster got there. No doubles, strays, measuring errors or own motion are in these numbers.
