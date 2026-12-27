# TID2, second program: report

**The words, by the lines:** word 1 CANNOT TELL. Word 2 AS MUCH AS ASKED, by the letter only. Word 3 PART OF IT. Control T passes. FRAGILE.

In short: the clusters are clearly long along the disc, far more than the galaxies' law asks. On average they are about two thirds as long as Newton asks in my chain. How the shape changes from cluster to cluster follows Newton's asking only weakly. That is why word 1 is not NEWTON'S TIDE.

## What I did

- **Clusters.** 1,700 vote, 664 were seen before (`sample.py`). The first program has 1,696.
- **Measure.** E = sum(w cos 2a) / sum(w), w = u^3/(4+u^2), u the distance over the cluster's half-star radius. Made-up clusters showed that weight on the outside gives the clearest signal (`try2.py`). The weight stops growing fast far out, so one far star cannot lead. The price: strangers at the edge count a lot.
- **Made-up clusters** (`nbg.py`). 42 batches of 24 with Newton, star by star (about 80 to 4,500 stars). 9 batches with the law on the canonical footing, 6 on the other, with a smooth round pull about a fixed middle. Half are born turning with the Galaxy, half not. Squeeze over stretch from 0.5 to 5.2.
- **Asking** (`core.py`, `ask.py`). Each real cluster is laid beside the 10 nearest in spread, mass, age and squeeze, from the same side, with the same number of stars. One curve for lost stars is found for the whole list. A smooth function takes out the noise.

## Made-up skies, before the reading (`OUT_mocks.txt`)

- 14 of 15 words right, none wrong, one CANNOT TELL.
- Newton without strangers (3): F 0.98 to 1.03. Newton with 1 stranger in 25 (3): F 0.67 to 0.80, and one of them CANNOT TELL.
- Law (6): F 0.03 to 0.20. Drawn out along the disc (3): F 1.13 to 1.15, with the constant free -0.02 to 0.08.
- An earlier round was thrown away: the clusters set aside as truth were all born not turning (`OUT_mock_first_uneven_split.txt`). A second round was stopped to save more numbers (`OUT_mock_1.txt`). Word 3 was counted wrongly in the running skies and mended before the reading.
- **What these skies did not test:** stars were lost in the same way in small and wide clusters. See "After the reading".

## The reading (`OUT_read.txt`)

| | value |
|---|---|
| F, nothing free | 0.681 +- 0.032 |
| F, constant free | 0.254 +- 0.092 |
| the constant | 0.063 +- 0.012 |
| mean E seen / Newton / law | 0.137 +- 0.004 / 0.175 / 0.042 |
| T | 0.0009 +- 0.0040 |
| outer less inner ring: seen / Newton / law | 0.241 +- 0.011 / 0.308 / 0.055 (mark met) |
| cos 2f part: seen / Newton / law | 0.047 +- 0.007 / 0.048 / 0.018 (mark met) |
| squeeze mark, F with constant free | 0.254 +- 0.092 (not met) |

- **Word 1.** F with nothing free is 5.7 errors above 0.5. With the constant free it is 2.8 errors above 0 and 2.7 errors below 0.5. NEWTON'S TIDE and DRAWN OUT both fail: CANNOT TELL. It missed DRAWN OUT narrowly.
- **Word 2.** F runs from 0.51 to 2.38 under the changes, 0.46 to 2.55 with twice the errors. It holds 1. The 2.38 comes from one change, one star in ten a stranger, and that asking does not look like the real clusters (contrast 0.07 asked, 0.24 seen). Without it the top is 1.001, from "sizes 10 per cent up". So this word hangs on a hair.
- **Ways of losing stars.** Far out is nearer; thin gives F 0.725 +- 0.031.
- **FRAGILE.** Word 1 changes in 7 tests. To DRAWN OUT: born slow, nearer half, low half, few stars. To NEWTON'S TIDE: strangers, brighter half, the ring alone (F 1.21 +- 0.07).
- **Pull asked for.** 1.5 times Newton's at the listed masses (1.42 to 1.62).
- **The 664 seen before.** F 1.05 +- 0.04, with the constant free 0.40 +- 0.12: CANNOT TELL as well. They are longer than the voting ones.

## Attacks written before the reading (`OUT_attack.txt`)

1. The clusters are long along the disc to 0.2 degrees.
2. Laid along the sky's equator, the shape is gone (E -0.004 +- 0.005). T there is 0.015 +- 0.006, 2.7 errors, unexplained.
3. Asked shapes dealt to the wrong clusters: F with the constant free -0.07, spread 0.08. The right ones give 0.25, about 4 spreads away. So there is some pattern.
4. By dust and height on the sky: F stays 0.56 to 0.88. No sign that dust makes the shape.
5. By quarters: seen follows asked in place, squeeze, age and cos 2f, but **not in spread**. Seen rises from 0.095 to 0.201 with spread; asked stays near 0.16 to 0.18.
6. With dust, distance, height and star number also free, F is 0.07 +- 0.12. **This attack hits:** the pattern does not survive it.
7. Ring by ring the shape grows outward, from 0.003 to 0.33.
8. Stars of low and high probability show nearly the same shape.

## After the reading: no vote (`after.py`)

Attack 5 pointed at my own chain. I had used one curve of lost stars for all clusters. Taken apart by spread, the most compact quarter of the real list lacks about 60 to 75 per cent of the stars asked near the edge, and the widest quarter lacks none. I tried two repairs, and give both:

| repair | F | F, constant free | word 1 |
|---|---|---|---|
| a curve for each of four groups of spread | 0.845 +- 0.036 | 0.660 +- 0.105 | NEWTON'S TIDE, all three marks |
| 4 strangers in 100, curves unchanged | 0.877 +- 0.037 | 0.465 +- 0.107 | CANNOT TELL |

The first is nearer to what the rules ask ("as many lie at each distance as in the real list"). But I chose it after seeing the result, and it moves the answer the way one would like. It must not replace the word above. It was not tried on made-up skies.

## What may be wrong with the test

- The free-constant line hangs on how lost stars are treated, cluster by cluster. The rules do not say if the curve is one for all or one for each kind of cluster. That choice alone changes word 1 here.
- Strangers and lost stars pull opposite ways at the edge, and distances from the middle alone cannot tell them apart.
- "Sizes 10 per cent up or down" moves F from 0.56 to 0.91. Word 2 can hardly fail with such wide changes.
- My changes were asked with stars lost far out only. For the other way I would have laid the same steps on it; this was not needed.
- The made-up stars lose no mass with age and have no pairs. The disc's squeeze is held steady in time.
- Few made-up law clusters are as wide as the widest twentieth of the real list.

## Blindness

I opened none of the forbidden files. But the notes handed to me at the start, before any work, held an index of this programme's earlier results. It has one line on TID1 (stars leave along the line to the Galaxy's centre as Newton says; the law inside clusters is out) and a commit line on TID2's rules. No shape and no result of TID2 was in it. So I knew which way the sister test had gone. My choices were fixed before the reading (`FROZEN_PROGRAMS.txt`, two entries; the second changed the job lists and how `read.py` uses them).
