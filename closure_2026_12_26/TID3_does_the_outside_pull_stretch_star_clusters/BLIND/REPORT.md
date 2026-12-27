# TID3, second program: report

**The words, by the lines:** word 1 NOT STRETCHED. Word 2 ROUND AS NEWTON SAYS. Control passes. FRAGILE (few stars; the middle ring alone).

In short: the hearts of the clusters are nearly round, as Newton asks. MOND with the outside pull asks for hearts about twice as long as they are. The middle rings are longer than Newton asks, by the same amount from every side; that is not explained here.

## What I did

- **The pull** (`next_nb.py`). AQUAL's closed form was checked three ways: it solves the equation, the flux is 1.000000, and the chip agrees with the slope of the potential (`OUT_next_test.txt`). QUMOND's form was derived and checked in the same way (`OUT_next_testq.txt`). Without the tide, clusters born in balance keep a long axis of 1.15 to 1.19 (1.15 asked); clusters born round reach about 1.12.
- **Made-up clusters.** Set A (AQUAL canonical, in balance), B (the same, born round), C (AQUAL alt, in balance), N2 (Newton, new births): 240 each. Q (QUMOND canonical): 144. N1: the 1,008 Newton clusters of my TID2. Half of the batches are born wide. A, B, C, Q and N2 start from the same random numbers, batch by batch.
- **Asking** (`chain.py`, `ask_real.py`). Newton's shapes N come from N1 and N2 together, at the cluster's own squeeze. MOND's step is (A - N2), and so on, scaled with the outside pull at the cluster's place. The two helpers are asked by my own clusters: 1.4 times the even pull, and the thin edge lost.
- **Measure of the heart:** sum(r cos 2a)/sum(r) within a quarter of the tidal radius. The innermost stars, whose angle hangs on where the middle is put, count little. Ring: mean cos 2a from a quarter to a half. The middle is the median place in both directions.
- **Lost stars:** one curve for each of four groups of spread. On made-up skies this and one curve for all gave the same mean U within 0.04 (single skies within 0.1). I took the groups because the real lists differ that way (distances only).

## Made-up skies, before the reading (`OUT_skyfit.txt`)

16 skies. Even seeds lose stars by spread, as the real list does. Seeds 2 and up lose the thin edge in 3 lists of 10. Seeds 4 and up have 3 strangers in 100. The truth came from clusters the asking never used.

| sky | U in K, asked with A | with B | words |
|---|---|---|---|
| Newton (6) | 0.14, spread 0.04 | 0.08, spread 0.08 | NOT STRETCHED 6 of 6 |
| Set A (5) | 0.96, spread 0.06 | 0.70, spread 0.05 | CANNOT TELL 5 of 5 |
| Set B (5) | 0.68, spread 0.02 | 0.64, spread 0.04 | CANNOT TELL 5 of 5 |

- The chain tells the two apart and never took one for the other. But it is one-sided: with the full errors it never said STRETCHED. U in B falls to about 0.5 in MOND skies, right at the line. With my first guess of the errors (0.10 and 0.15) several said STRETCHED.
- Newton skies come out a little above 0 in K, by about 0.1.
- These skies had 108 made-up clusters in each new set. The reading had 240. The skies were not asked with set C.
- **Error of U from the made-up clusters** (`OUT_liberr.txt`), in K: A 0.055, B 0.093, C 0.045. In B: 0.085, 0.089, 0.045. All under 0.1.

## The reading (`OUT_read3.txt`)

2,364 clusters, 2,359 with a heart, 245,200 stars in hearts. Errors count the clusters and the made-up clusters.

| set | U in K | U in B | heart alone | ring alone |
|---|---|---|---|---|
| A | 0.21 +- 0.08 | 0.17 +- 0.11 | 0.11 +- 0.11 | 0.46 +- 0.09 |
| B | 0.24 +- 0.12 | 0.21 +- 0.12 | 0.09 +- 0.14 | 0.65 +- 0.12 |
| C | 0.20 +- 0.08 | 0.16 +- 0.09 | 0.09 +- 0.09 | 0.51 +- 0.09 |
| Q (no vote) | 0.32 +- 0.09 | 0.32 +- 0.12 | 0.19 +- 0.11 | 0.55 +- 0.09 |

- **Word 1.** U is below 0.5 everywhere, and below 1 by 6 errors or more in K and by more than 6 in B.
- **Word 2.** U is within 3 errors of 0, but only just in K: 2.6 for A and 2.5 for C. Newton skies gave 0.14 with A, so 0.21 is no surprise.
- **Control.** Mean sin 2a: heart -0.0007 +- 0.0021, ring 0.0050 +- 0.0028.
- **Helpers in K (set A).** Ring constant 0.019 +- 0.004, strength step 0.40 +- 0.21, thin share 0.04 +- 0.26. The heart constant in B is 0.003 +- 0.003: nothing is needed there.

**Against the direction of view** (end on to side on):

| cos 2f | heart seen | Newton | A | ring seen | Newton | A |
|---|---|---|---|---|---|---|
| -1.0 to -0.8 | 0.021 +- 0.005 | 0.014 | 0.013 | 0.064 +- 0.009 | 0.056 | 0.050 |
| -0.8 to -0.3 | 0.013 +- 0.005 | 0.014 | 0.025 | 0.072 +- 0.007 | 0.057 | 0.069 |
| -0.3 to 0.3 | 0.027 +- 0.005 | 0.016 | 0.045 | 0.086 +- 0.005 | 0.062 | 0.097 |
| 0.3 to 0.8 | 0.021 +- 0.005 | 0.023 | 0.060 | 0.099 +- 0.007 | 0.073 | 0.126 |
| 0.8 to 1.0 | 0.030 +- 0.005 | 0.025 | 0.064 | 0.105 +- 0.008 | 0.086 | 0.137 |
| all | 0.022 +- 0.002 | 0.018 | 0.041 | 0.085 +- 0.003 | 0.067 | 0.096 |

**FRAGILE list.** Word 1 changes in two: few stars (U 0.38 to 0.49, error 0.2) and the ring alone. Both give CANNOT TELL, none STRETCHED. It holds in the other 18 of 20 tests. Word 2 is weaker: it turns to NOT NEWTON'S EITHER for QUMOND, Newton born at rest, Newton born fast, own pull under a tenth, and probability 0.5 or more.

## Attacks written before the reading (`OUT_attack3.txt`)

1. **Turned by 45 degrees:** U 0.08 +- 0.06. Nothing, as it should be.
2. **MOND's steps dealt to the wrong clusters:** U 0.14 to 0.18 +- 0.05, about as large as the real 0.21. So the small rest above 0 is not a sign of MOND's pattern.
3. **A false even stretch of 0.02 added to every heart, or taken away:** K moves by 0.25 to 0.29 (to about 0.5, or about 0). B does not move at all. K leans on the hearts being right to 0.02; B guards it.
4. **By side of view:** K is 0.19, 0.14 and 0.33 for side on, between and end on (set A). B is too weak in thirds.
5. **By spread:** below 0.35 for the three narrower groups. **The widest quarter is weak:** 0.09, 0.71 and 0.52 with A, B and C, errors 0.2 or more. Those are the clusters where the outside pull rules most, and there I cannot tell.
6. **Dust and height:** no change of note; 3 degrees or more from the plane gives 0.26 to 0.39.
7. **Plain mean cos 2a in the heart:** K 0.14 to 0.20.
8. **Helpers left out, one at a time:** K 0.16 to 0.24.
9. **Step not scaled with place:** K 0.22 to 0.27.
10. **Made-up clusters halved by lot, three times:** K 0.12 to 0.26.

## What surprised me

The middle rings are longer than Newton asks by 0.019 +- 0.004, from every side alike. The hearts do not show it. Alone, the ring lies halfway between Newton and MOND. A free constant takes it up, as the rules foresee, but nobody has said what it is.

## What may be wrong with the test

- The ring constant is a gift. Without any constant (C) U is 0.31 to 0.36, still far from 1.
- The test is one-sided: in my hands it can say NOT STRETCHED but hardly STRETCHED. Six Newton skies and ten MOND skies are few.
- U in MOND skies comes out near 0.65 with set B, not 1. Against that, the real 0.24 is less far off than against 1. It is still below every one of the ten MOND skies (lowest 0.59 with B, 0.67 with A).
- Set B leans on the birth: how round a cluster is born still shows in the young and the wide ones.
- Made-up clusters have no pairs, no mass loss with age, and a steady squeeze. The outside pull is taken along the line to the centre, from a flat turning curve.
- The new sets were made with the squeeze near the Sun. Their step is used at all places.
- All of it holds for the law mu = g/(a0+g). For a faster switch-off U = 0.6 stands for MOND. Then the distance is smaller: 0.6 - 0.24 is 3 errors with B, about 5 with A and C.

## Blindness

- I opened none of the closed files.
- **Not blind in one part.** In my own TID2 reading I had printed the mean shape ring by ring for the 1,700 clusters: 0.003 within 0.15 of the tidal radius and 0.039 from 0.15 to 0.3. So I knew that hearts are nearly round on average. I had never seen hearts against the direction of view.
- The rules page itself tells how the first program did on its made-up skies. The notes loaded at my start say how TID1 came out.
- Programs were fixed before the reading (`FROZEN_PROGRAMS.txt`), and it was read once. Nothing was changed after.
