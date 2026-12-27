# TID4: a wrong sign in our first programs on star clusters. Mended and read again: no word changes

2026-12-27. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical / alt) never pooled. No new reading of the sky: the same stars, the same programs, one sign mended.

## Answer
**The squeeze of the Galaxy's disc on a star cluster is 4 pi G rho PLUS 2(A^2 - B^2). Our first programs in TID1, TID2 and TID3 had a MINUS there.** So every real cluster was given a squeeze 0.22 stretches too weak: near the Sun 3.14 times the stretch instead of 3.36. All was computed again with the right sign. **Every word of the three lanes stays the same, on both footings.** The second programs, written by others, do not have this slip.

**Corrected later the same day:** this page first said that the second programs "had the right sign from the start". For the drift that was wrong. That program leaves the part 2(A^2 - B^2) out, so its squeeze is 3.25 stretches where 3.36 is right. With the part put in it reads **F = 1.41 +- 0.16 instead of 1.30 +- 0.14. Its two words stay, the first only just: the line is 1.45** ([second_drift.out](second_drift.out)). The step of 0.10 is no more than chance: the clusters had to be made anew, and two sets of 126 differ in F by about 0.09 by chance alone ([second_drift_chance.out](second_drift_chance.out), no vote). The second programs for shapes and hearts take a flat turning curve, for which this part is zero (3.38 near the Sun).

| first programs | wrong sign | right sign |
|---|---|---|
| TID1, the drift: F (1 = as Newton asks) | 0.75 +- 0.09 | **0.74 +- 0.09** |
| TID1, speeds asked by Newton, two sets of clusters (0.247 and 0.242 km/s are read) | 0.262, 0.240 km/s | **0.265, 0.243 km/s** |
| TID2, the shapes: F with nothing free (1 = Newton) | 1.19 +- 0.05 | **1.11 +- 0.05** |
| TID2, with a constant free | 0.87 +- 0.08 | **0.87 +- 0.08** |
| TID3, the hearts: U in the four cases (0 = Newton, 1 = MOND) | 0.16, 0.18, 0.14, 0.12 | **0.10, 0.19, 0.11, 0.13** (each +- 0.10 to 0.12) |
| TID1, the drift, SECOND program: F (here a part was left out, now put in) | 1.30 +- 0.14 | **1.41 +- 0.16** |

All numbers and all words side by side: [compare.out](compare.out). The program applies the fixed rules again and fails if a word differs.

## How it was found, and how we know which sign is right
- **Found while writing the proofs in Lean** for the formulas of our paper on these lanes.
- **Proved** (Lean, theorem `squeeze`, in the paper's folder) from Poisson's equation, for any galaxy that is the same all around.
- **Tested by differences** on three galaxies whose pull is known exactly ([sign_test.out](sign_test.out)). Around a point of mass, where nothing is spread out, the wrong sign gives -1 where +1 is right.

## What was done
- **Changed: four places in three files** ([right_sign.diff](right_sign.diff)), nothing else. The committed programs of the three lanes stay as they were read; the mended ones ran in a separate copy ([runs/](runs/)). With the old sign the same way of running gives the committed readings of TID2 and TID3 byte for byte.
- **TID1:** all 168 made-up clusters of the first program and the 80 under the galaxies' law were computed again, then the drift and the speeds. (They were made with 3.14; now they have 3.36.) New made-up clusters differ by chance too, so small shifts here mean nothing.
- **TID2 and TID3:** the made-up clusters there stand on a grid of squeezes, and each is right for its own. Only the squeeze given to each real cluster was wrong. So the clusters stay and the reading was done again.
- **The second program for the drift**, added later the same day: one line put right, then its 126 made-up clusters, what they ask of each real cluster, and the reading ([runs/second_drift.sh](runs/second_drift.sh)). The measured slopes are the same as before.
- **Not done again:** the made-up skies. They were made and read with the same squeeze, so they test the method as before.

## What moved most
- **The shapes.** Newton now asks for a little more flattening (0.091 instead of 0.083, where 0.104 is read), so F falls from 1.19 to 1.11. Two weak rows stay weak: clusters with few stars 0.47 +- 0.15, the older table 0.44 +- 0.08, both under the line of 0.5 as before. So word 1 stays FRAGILE by the same two.
- **The middle rings of TID3.** Newton asks 0.065 instead of 0.060, where 0.086 is read. They stay flatter than Newton asks.

## Which numbers to quote
The numbers with the right sign, from this page. The words that count are still the ones both programs give. The second programs for shapes and hearts are not touched.

**Published:** the paper on TID1 to TID4 is on Zenodo, doi:10.5281/zenodo.25686331 (TIDN, version 1.0, 27 December 2026). No word here changes.
