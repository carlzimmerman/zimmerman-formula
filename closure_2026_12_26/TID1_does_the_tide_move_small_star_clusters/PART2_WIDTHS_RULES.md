# TID1, part 2: do Newton, the tide and hidden doubles account for the speeds? Frozen rules

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt side by side, never pooled. Written before any real star's motion was set beside what is asked here. Committed alone.

## Question
OCL1, OCL3 and our paper left about 0.25 km/s in small clusters unexplained (Newton asks for 0.16 to 0.20, read is 0.27 to 0.28). They used Newton's plain formula for a round ball at rest. Here the same clusters are laid beside clusters computed star by star in the Galaxy's tide (part 1), with the real stars' errors and with hidden doubles put in, seen from their side and read by the same star-by-star fit. **What that fit gives for the made-up ones is what is asked.** No number is fitted to the real clusters.

## Sample
Up to 250 stars, over 100 million years old, nearer than 2 kpc, stars as in OCL3 (Gaia DR4): **407 clusters not read before by OCL1, and 116 that were**. Asked in the middle (`tid1_fore.out`):

| | Newton's plain formula | Newton, tide, doubles | the law |
|---|---|---|---|
| not read before | 0.198 | **0.260** | 0.671 / 0.702 km/s |
| read before | 0.163 | **0.240** | 0.611 / 0.640 |

## Measure
B: 0 = Newton, tide and doubles; 1 = the law; one B for all clusters in a single fit (OCL1's tools), own scatter free. Total error e, in quadrature: clusters drawn again; masses and sizes wrong by 0.1 dex; other births; other doubles, or 1.4 times as many; errors as quoted or 1.3 times.

**Known answers** (`tid1_widths_known.out`; sizes wrong by 0.07 dex, masses by 0.1, doubles by another recipe): Newton and tide reads B = +0.06, +0.07 (not read before +0.07, +0.07; read before +0.03, +0.05), with 0.15 km/s of anything else added +0.21, the law +0.98.

## Words
**3. What is left in the speeds** (each footing; each of the two sets)
- **NOTHING LEFT:** B within 2 e of 0, and e at most 0.15.
- **SOMETHING LEFT:** B at least 3 e above 0.
- **CANNOT TELL:** anything else.

**4. Whose pattern** (all 523 together; log likelihood). Rivals with one number fitted each: Newton times a number; Newton and one steady speed for all; the law with a smaller a0.
- **THE TIDE'S:** Newton, tide and doubles, with NO number fitted, is at least 5 better than every rival.
- **NOT THE TIDE'S:** at least one rival is 5 or more better.
- **CANNOT TELL:** anything else.
On the two made-up tide skies it is 18 and 27 better than the best rival; with 0.15 km/s of something else it is 125 worse.

**5. The law, on this footing:** RULED OUT if B is at least 3 e below 0.97 in both sets. Else CANNOT TELL.

**FRAGILE** if a row marked * changes word 3 or 5 (its own error in place of the drawn-again part of e).

## Rows
nearer and beyond 1.2 kpc*; over 250 and 100 to 250 million years*; size under and over 0.35 of the tidal radius*; errors below 0.08 km/s*; RUWE below 1.15*; membership above one half*; along the clusters' own motion; no doubles in the fit; 30 to 100 and under 30 million years; more than 250 stars.

## Known before, said openly
**Word 3 can be guessed, so it is not a blind test.** OCL3's page gives A = +0.232 +- 0.016 (0 = Newton's plain formula, 1 = the law) for its fresh small clusters over 100 million years; its second program 0.21 to 0.30. On that scale the tide and doubles ask for +0.235. For the clusters OCL1 had read, OCL1 gave 0.42 and 0.41 (second program 0.37, 0.35), where +0.286 is asked. The tide was put in because I looked for what could fill this gap; nothing in it was tuned to the gap (the births are a plain grid, fixed before any comparison; one change after I saw the first made-up skies: doubles are now also put into what is asked, because without them made-up tide skies read B = +0.15 instead of 0).
Not known: word 4, the slopes against those asked, the rows, and everything for the set read before with DR4 motions over 100 million years.

## Weak points
- Mass inside the tidal radius and half-star radius come from the old catalogue. e is mostly the 0.1 dex in mass.
- Doubles: the same recipe goes into what is asked and into the fit. Rows and e carry two others.
- A plain-formula cluster and one computed star by star differ even without a tide (up to 0.29 of the width, `tid1_check.out`). So "the tide" here means Newton done properly, tide included.
- The law with an outside pull (usual MOND) would add at most about 20 per cent to Newton's speeds. e is too large to see that.
