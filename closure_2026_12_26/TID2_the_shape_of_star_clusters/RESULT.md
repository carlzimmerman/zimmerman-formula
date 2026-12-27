# TID2: star clusters are flat at the edge, along the disc; that the tide makes them so, only one of two programs shows

2026-12-26. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings (canonical / alt) never pooled. Rules and programs were committed alone before the reading ([FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), 965cc2be47), made-up skies too ([addendum A](ADDENDUM_A_BEFORE_THE_READING.md), 5f12176ec2). Read once by each of two programs, the second by a writer who saw none of the first one's numbers ([report](BLIND/REPORT.md)). By the rules the words are the ones both give; where they differ, the weaker one.

## Answer
| | first program | second program | **the word that counts** |
|---|---|---|---|
| **1. Who shapes them** | NEWTON'S TIDE | CANNOT TELL | **CANNOT TELL** |
| **2. As much as asked?** | AS MUCH AS ASKED | AS MUCH AS ASKED (by a hair) | **AS MUCH AS ASKED** |
| **3. The tide's pattern** | THE TIDE'S PATTERN | PART OF IT | **PART OF IT** |
| **4. Control** | clean | clean | **clean** |

Word 1 is FRAGILE in both.

**What both programs see.** Star clusters are drawn out along the disc, and far more than the galaxies' law would leave in a cluster born round: that answer lies 24 and 21 counting errors away. (The changes in the list move F much more than these errors, see the range below.) The long axis lies in the plane of the disc (0.6 +- 0.8 degrees in the first program, 0.2 in the second). The middle is round and the flattening grows outward. Clusters seen from the side are flatter than those seen end on. Ring by ring the two programs read the same shapes.

**What only the first one shows.** That the flattening also changes from cluster to cluster as the tide asks: more where the disc presses harder, and with size, mass and age. Without that, clusters could be flat for another reason, say from birth. So by our rules this test alone does not say that the tide shapes them, and it does not rule the galaxies' law out. TID1's leaving stars do.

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

**The one curve turns the word, in both programs, and on made-up skies of Newton it reads too low.** So we take the first reading for the better one. The rule was fixed beforehand, though, and the words that count stay the weaker ones. A limit of this check: the made-up skies carry the real distances of each cluster's stars, so they know that the lists differ from cluster to cluster, but not why.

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
- **One of its attacks hits.** With dust, distance, height and star number free as well, F with a free constant is 0.07 +- 0.12: no pattern is left.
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
- For half an hour this page gave the second program's range as 0.51 to 2.38, without twice the errors that the first one's range has. Mended the same evening.

Programs and outputs: `tid2_gpu.py`, `tid2_law.py` (clusters), `tid2_ask.py` (what is asked), `tid2_skies.py` (made-up skies), `tid2_read.py` (the reading), `tid2_after.py`, `tid2_attack.py`, `tid2_young.py`, `tid2_young_ask.py`, `tid2_howlong.py`, `tid2_onecurve.py`, `tid2_swing.py` (after it, no vote), `BLIND/` (the second program).
