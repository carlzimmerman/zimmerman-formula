# TID2: star clusters are flat at the edge, along the disc; by the fixed rules only one of two programs shows that the tide makes them so

2026-12-26. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical / alt) never pooled. Rules and programs were committed alone before the reading ([FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), 965cc2be47), made-up skies too ([addendum A](ADDENDUM_A_BEFORE_THE_READING.md), 5f12176ec2). Read once by each of two programs, the second by a writer who saw none of the first one's numbers ([report](BLIND/REPORT.md)). By the rules the words are the ones both give; where they differ, the weaker one.

## Answer
| | first program | second program | **the word that counts** |
|---|---|---|---|
| **1. Who shapes them** | NEWTON'S TIDE | CANNOT TELL | **CANNOT TELL** |
| **2. As much as asked?** | AS MUCH AS ASKED | AS MUCH AS ASKED (by a hair) | **AS MUCH AS ASKED** |
| **3. The tide's pattern** | THE TIDE'S PATTERN | PART OF IT | **PART OF IT** |
| **4. Control** | clean | clean | **clean** |

Word 1 is FRAGILE in both. **A later look, which has no vote, brings the two together:** see "Where the two programs meet".

**Mended on 2026-12-27:** the first program gave every real cluster a squeeze that is too weak by 0.22 stretches (3.14 instead of 3.36 near the Sun): a wrong sign of ours. With the right one it reads F = 1.11 +- 0.05 with nothing free (was 1.19) and 0.87 +- 0.08 with a constant free (as before). **No word changes, and it is FRAGILE by the same two rows.** The first program's numbers below stand as first read; the new ones are in [TID4](../TID4_the_right_sign_in_the_squeeze/RESULT.md). The second program is not touched: it takes a flat turning curve, for which the part with the wrong sign is zero.

**What both programs see.** Star clusters are drawn out along the disc, and far more than the galaxies' law would leave in a cluster born round: that answer lies 24 and 21 counting errors away. (The changes in the list move F much more than these errors, see the range below.) The long axis lies in the plane of the disc (0.6 +- 0.8 degrees in the first program, 0.2 in the second). The middle is round and the flattening grows outward. Clusters seen from the side are flatter than those seen end on. Ring by ring the two programs read the same shapes.

**What only the first one shows by the fixed rules.** That the flattening also changes from cluster to cluster as the tide asks: more where the disc presses harder, and with size, mass and age. Without that, clusters could be flat for another reason, say from birth. So by our rules this test does not say that the tide shapes them, and it does not rule the galaxies' law out. TID1's drift rules the law out. It does not say what makes the clusters flat.

| | first program | second program |
|---|---|---|
| clusters that vote, seen by nobody here before | 1,693 | 1,700 |
| F, nothing free (0 the galaxies' law, 1 Newton) | **1.19 +- 0.05** | **0.68 +- 0.03** |
| F, a constant free | **0.87 +- 0.08** | **0.25 +- 0.09** |
| the constant | +0.029 +- 0.005 | +0.063 +- 0.012 |
| range over the changes, nothing free, with twice the errors | 0.73 to 1.77 | 0.46 to 2.55 |
| mean shape, each in its own measure (Newton, the law) | 0.104 +- 0.004 (0.083, 0.020) | 0.137 +- 0.004 (0.175, 0.042) |
| outer less inner ring (Newton, the law) | 0.232 +- 0.011 (0.197, 0.039) | 0.241 +- 0.011 (0.308, 0.055) |
| change with the direction of view (Newton, the law) | 0.037 +- 0.006 (0.031, 0.003) | 0.047 +- 0.007 (0.048, 0.018) |
| tilt, should be 0 | +0.002 +- 0.003 | +0.001 +- 0.004 |
| pull asked for, times Newton's | 0.6 or 1.5, by the way stars are lost | 1.5 |

## Why the two programs differ
The lists hold fewer stars near the edge than made-up clusters do, and not all lists alike. By the second program, from distances alone, the most compact quarter of the clusters lacks 60 to 75 per cent of the stars asked near the edge, the widest quarter none. The first program follows each cluster's own list. The second takes one curve of lost stars for all. After both readings we exchanged the ways (`tid2_onecurve.py`; no vote). Each pair is F with nothing free; F with a constant free:

| | each cluster's own list | four curves, by spread | one curve for all |
|---|---|---|---|
| real shapes, first program | **1.19; 0.87** NEWTON'S TIDE | 1.10; 0.80 NEWTON'S TIDE | 0.86; 0.45 CANNOT TELL |
| real shapes, second program | not done | 0.85; 0.66 NEWTON'S TIDE | **0.68; 0.25** CANNOT TELL |
| 5 made-up skies, Newton (truth 1; 1) | 0.97 to 1.09; 0.83 to 1.08 | 0.93 to 0.98; 0.76 to 0.92 | 0.74 to 0.94; 0.55 to 0.79 |
| 3 made-up skies, clusters born flat and held by the law | 1.53 to 1.65; -0.14 to 0.19 | 1.51 to 1.57; -0.10 to -0.05 | 1.29 to 1.35; -0.19 to 0.07 |
| 2 made-up skies, the law (truth 0; 0) | -0.02 to 0.02; -0.05 to 0.04 | -0.04 to -0.01; -0.10 to -0.09 | -0.04 to -0.03; -0.07 to 0.01 |

**The one curve turns the word, in both programs, and closes about two thirds of the gap.** 0.86; 0.45 against 0.68; 0.25 stays open. On made-up skies of Newton it reads too low, but still gives NEWTON'S TIDE in all five. This check leans toward the first program: its made-up skies carry the real distances of each cluster's stars, so they lose stars cluster by cluster, as that program assumes. It does not show which way is right. The rule was fixed beforehand, and the words that count stay the weaker ones.

## Where the two programs meet
**A free constant is not the clean guard we took it for.** The independent reader of the paper made from these lanes pointed this out. A part of the flattening may be the same in all clusters at the same share of their tidal radius, whatever the tide does there. To see what such a part does, we gave every star the direction of a star equally far out in some other cluster (`tid2_common.py`, [tid2_common.out](tid2_common.out); after both readings, no vote). Then only the common part is left, and the fits do not read zero:

| F | first, own lists | first, four curves | first, one curve | second, one curve |
|---|---|---|---|---|
| real clusters, a constant free | 0.87 +- 0.08 | 0.80 +- 0.08 | 0.45 +- 0.09 | 0.25 +- 0.10 |
| a sky with the common flattening alone | 0.40 | 0.09 | -0.26 | -0.67 |
| the real clusters stand above it by | 5 errors | 7 | 7 | 9 |
| **real clusters, a free share of the common flattening too** | **0.65 +- 0.08** | **0.68 +- 0.08** | **0.61 +- 0.08** | **0.65 +- 0.10** |
| made-up skies of Newton, the same fit | 0.76 to 0.98 | 0.63 to 0.82 | 0.70 to 0.84 | 0.45 to 0.98 |
| made-up skies without the tide's shapes (the law, or born flat) | -0.15 to 0.08 | -0.21 to -0.05 | -0.08 to 0.09 | -0.02 to 0.16 |
| the 664 clusters without a vote, the same fit | 0.68 +- 0.14 | 0.64 +- 0.14 | 0.61 +- 0.14 | 0.78 +- 0.12 |
| dust, distance, height and star number free as well | 0.39 +- 0.13 | 0.58 +- 0.16 | 0.42 +- 0.15 | 0.44 +- 0.12 |
| made-up skies of Newton, that fit | 0.76 to 1.00 | 0.74 to 1.02 | 0.85 to 1.05 | 0.50 to 1.27 |

- **With the common part free, both programs see the tide's pattern,** in two separate sets of clusters and in every way of counting lost stars. They read 0.65, where made-up skies of Newton read 0.84 and 0.76 on average; the second program's 0.65 lies inside what its own Newton skies give. With dust, distance, height and star number free as well they read 0.39 and 0.44, where those skies read 0.87 and 0.92.
- **How strongly the clusters follow the tide this look cannot say:** between about half and all of what is asked.
- **The rest is a flattening alike in all clusters.** Newton's skies have a common part too, but the real one is larger: a share of 0.49 +- 0.07 against 0.18 to 0.38 in the first program, 0.75 +- 0.08 against 0.15 to 0.37 in the second (0.39 and 0.61 in the 664 clusters without a vote). We do not know where the excess comes from. The lists are one candidate.
- **This was worked out after both readings, and the same hand put this fit to both programs.** So it is no second blind reading, and it changes no word. Whether the common flattening grows a little more or less steeply outward does not matter: F moves by 0.03 at most.

## Other causes that were looked for
**The swing through the disc is not the reason.** Both programs take the squeeze of the disc at the cluster's present height, but clusters swing up and down. With the squeeze averaged over each cluster's own swing the first program reads 1.20 with nothing free and 0.88 to 0.90 with a constant, instead of 1.19 and 0.87 (`tid2_swing.py`; no vote).

![The shapes, first program](tid2_shapes.png)

*a. The 1,696 clusters laid on one another; lines of equal density: real (black), Newton and the tide (blue), the galaxies' law (orange). b. Ring by ring. c. Against the direction of view. d. Against age; left of the dashed line no vote.*

## Without any model
- **1,306 of the 1,696 are drawn out along the disc,** 77 per cent. Made-up skies give 73 to 78 per cent for Newton and 56 for the law.
- **The long axis lies 0.6 +- 0.8 degrees from the plane of the disc.** The control (the same with sin 2a) is +0.002 +- 0.003.
- **Young clusters are almost round,** Q = 0.045 +- 0.017 under 10 million years, and by 50 million years they are as flat as asked. This speaks against flatness from birth. It also speaks against a fault of the lists, since the same finder drew up all of them; but young clusters stand out differently, so it does not rule one out.
- **It hangs on the disc, not on the instrument.** Measured from the grid of right ascension and declination, or from the ecliptic, the mean shape is -0.002 +- 0.004 and 0.014 +- 0.003, against 0.104 from the disc.

## The second program
- **Written blind,** with its own measure, its own made-up clusters (1,008 with Newton's pull, 216 and 144 with the law) and its own fit. On 15 made-up skies it gave 14 right words, no wrong one, one CANNOT TELL.
- **It knew how TID1 had come out,** from notes loaded at its start. It knew no shape and no number of TID2.
- **One of its attacks hits.** With dust, distance, height and star number free as well, F with a free constant is 0.07 +- 0.12: no pattern is left. With a free share of the common flattening besides, it is 0.44 +- 0.12.
- **Seven changes turn its word:** four into DRAWN OUT, NOT BY THE TIDE (born slow, nearer half, low half, few stars), three into NEWTON'S TIDE (strangers, brighter half, the ring from a quarter to a half alone).

## What does not fit
- **The widest clusters are flatter than asked, in both programs:** 0.176 +- 0.012 against 0.12 to 0.13 in the first, 0.201 against 0.155 in the second.
- **Something is left over with a constant free,** in both. In the first program made-up Newton skies in which the lists lose the thin edge leave 0.014 to 0.033, so a part may be the lists.
- **FRAGILE in the first program:** few stars (F with a constant 0.50 +- 0.14, the line is at 0.5) and the older table's sizes without weights for lost stars (0.46 +- 0.07) turn the word into CANNOT TELL.
- **The law asked here is a simpler one.** Its stars feel a smooth round pull, not each other one by one. With Newton's pull this simpler way comes out 18 per cent too round, so what the law asks may be low by a fifth: 0.024 instead of 0.020, where 0.104 is read.
- **Young clusters flatten more slowly than made-up ones.** Between 10 and 40 million years they read 0.08 to 0.09, where Newton asks 0.12 to 0.13. We cannot explain it.
- **The made-up clusters are simple.** Their stars keep their mass, none is born double, they go round the Galaxy in circles, and no gas cloud passes by.
- **One author's lists.** Members, masses, sizes and tidal radii come from two catalogues with the same first author. Both programs use them.

## What the words do not say
- **They choose neither form B nor ordinary gravity.** Both have plain Newton inside star clusters.
- **They do not touch MOND with the Galaxy's outside pull.** Its pull would be 1.3 to 1.5 times Newton's here, inside the range that the shapes allow. That is asked apart in TID3, by the hearts of the clusters.
- **Flat clusters are not new.** They were seen in single clusters in 2001 and in dozens in 2004 and 2021. Among 1,256 clusters, those whose stars' motions spread most unevenly do so mostly along the disc (Hu, Zhang and Esamdin 2021). That the shape a cluster is squeezed into can tell MOND from Newton was proposed in 2006 (Zhao and Tian). We found nobody who has weighed the pull by the shapes of many clusters. That is no proof that nobody has.

## Faults of ours
- `tid2_read.py` prints 0.70 times Newton's pull at its end because the answer lies below the end of its table. `tid2_attack.py` has the longer table and the right numbers: 0.58 and 1.45, by the two ways of losing stars.
- Before the reading, the second writer threw away a first round of made-up skies and mended a fault in how its program counts the marks of word 3. Both are in its report.
- Our first text for this page was written for two programs that agree. They do not, and the page now says so.
- This page said at first that TID1's leaving stars show what this test leaves open. That is a wrong step: the drift shows how stars move, not what makes the clusters flat. It also said that we take the first program's reading for the better one, on a check that leans toward that program. Both mended the same evening, after the paper's reader had named them.
- For half an hour this page gave the second program's range as 0.51 to 2.38, without twice the errors that the first one's range has. Mended the same evening.

Programs and outputs: `tid2_gpu.py`, `tid2_law.py` (clusters), `tid2_ask.py` (what is asked), `tid2_skies.py` (made-up skies), `tid2_read.py` (the reading), `tid2_after.py`, `tid2_attack.py`, `tid2_young.py`, `tid2_young_ask.py`, `tid2_howlong.py`, `tid2_onecurve.py`, `tid2_swing.py`, `tid2_common.py` (after it, no vote), `BLIND/` (the second program).

**Published:** the paper on TID1 to TID4 is on Zenodo, doi:10.5281/zenodo.25686331 (TIDN, version 1.0, 27 December 2026). No word here changes.
