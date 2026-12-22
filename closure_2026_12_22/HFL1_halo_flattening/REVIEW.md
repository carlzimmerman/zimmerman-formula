# REVIEW of HFL1 (RESULT.md, DEPARTURES.md)

**SOUND WITH FIXES.** The P1 table, its words and the P3 numbers match the outputs. Several sentences around them say more than the outputs do.

## To fix, most serious first

1. **"The blind repeat ... gives the same words and the same numbers to about 0.003" is false.** It is true only for the P1 words and the red middle values.
   - P2, log M* 11 to 11.5, FLAT-A, stars as listed: the blind run has NOT SETTLED on both footings (0.17 +- 0.05, 0.18 +- 0.06), the lane SATELLITE-LIKE (0.19 +- 0.06, 0.20 +- 0.06).
     With stars x 1.7 on alt, log M* 10 to 10.5, it has 5.4 +- 2.4 (FLAT-A) and 5.7 +- 2.4 (ROUND, NOT SETTLED) against 0.94 and 1.19 +- 0.63.
   - Blue FLAT-A, middle: 0.065 / 0.071 blind against 0.076 / 0.083. Upper edge for heavy red: 0.161 / 0.175 against 0.151 / 0.164.
   - Better: "The same P1 words; red middle values within about 0.001, blue ones and the range edges within about 0.012. Some P2 words differ."
2. **Summary: "It reaches the measurement only at the top of the input ranges."** For all red galaxies it does not: the tops are 0.128 and 0.139, the measurement 0.146. The sentence also hides that light red galaxies are SHORT.
   Better: "Even at the top of the input ranges it stays just below for all red galaxies (by 1.2 / 0.5 errors, which the frozen rule calls ENOUGH), and light red galaxies are SHORT (to be read as FRAGILE)."
3. **The paper's own remark is left out.** It says MOND predicts about zero for an isolated galaxy far out, and that its result is "more naturally explained" by triaxial dark halos. What it calls lacking is a quantitative, model-specific prediction.
   "Nobody had a number" is not the whole of it; add the unfavourable half.
4. **Certified: "So it falls as (size/distance)^2 whatever a0, kernel or star mass is."** T2 needs n < 0, n'/n <= 0 and Q >= 0, and is an upper bound only (DEPARTURES.md 8 says so).
   Better: "For every kernel with n < 0 and n'/n <= 0 it is at most 6 Q/r^2, whatever a0 and the star mass; for this kernel between 3 and 4.5." The sentence after it needs "of a lone galaxy, to first order in Q".
5. **"1.5 times flatter gives 1.48 times more."** 1.48 is the blind run's number. `hfl1_predict.out` has 1.36 to 1.44 in the red bins. "What moves the answer most" also fails for light red galaxies, where the light profile gives 1.5 up and 0.5 down.
6. **"FLAT-Q is within 2 to 4 per cent of it."** Red: 0 to 2.5 per cent. Blue: 5 to 9 per cent lower. And on alt FLAT-Q's word for light red galaxies is SHORT, FRAGILE, not SHORT; say it.
7. **P3: "probably a matter of how I set the checks."** That can hold for A5. A6 is a real shift: wide windows give 0.0159 against 0.0194. DEPARTURES.md 14 says 20 per cent lower; it is 18 (12, 22, 17 by column).
   Better: "A5's range was probably too narrow; A6 shows a window dependence of about 18 per cent whose cause is not established."
8. **"Neighbours of red galaxies are weakly lined up with them."** Seen for heavy lenses (mean 43.8 degrees). For light ones it is 44.9 degrees, a sum of 0.023 over 8.8 neighbours: not told apart from random. Say so.
9. **"What is then left would need 0.15 +- 0.05 or 0.35 +- 0.05"** is canonical only. Alt: 0.14 +- 0.05 and 0.41 +- 0.06.
10. **Limits: "it shows that the same reading cannot be carried over to red galaxies."** Too strong. It shows that ROUND with visible matter alone fails; ROUND plus an unseen part stretched by about 0.35 is not excluded.
    "The Milky Way wants a round halo, red galaxies a flat one" sets the pull about 1 kpc from a disc, at the Sun, beside red galaxies at 60 to 300 kpc. The data do not conflict; one reading of this law cannot serve both. Say that.
11. **"Gas at rest ... roughly 0.1."** The sentence after it rests on this guess. A potential a third as flattened as a total of 0.146 would give about 0.05, and the FLAT-A gap would be 3.5 errors, not two. Say how much hangs on it.
12. DEPARTURES.md 18 points to a reviewer's estimate "see RESULT.md"; RESULT.md has none. The section below can be used.
13. P3's mutation (sign of e2 flipped) proves nothing: A5 fails without it too. One line in DEPARTURES.md.

## Independent estimate of the neighbours' part (own route and code)

Each neighbour is an isothermal halo with speed^2 ~ sqrt(mass); the lens's own halo makes 0.6 of the round signal; the neighbour density falls as d^-0.6 to d^-1.0; the paper's estimator is applied to an off-centre halo at 64 to 200 kpc; counts from `hfl1_p3.out`.
- Mean angle 44 degrees for every neighbour: 0.031-0.049, 0.018-0.029, 0.012-0.019 by column; all red about 0.02.
- With the lane's own mean alignment in each column: 0.003-0.006, 0.005-0.008, 0.014-0.022; all red about 0.01. Heavy lenses with their massive neighbours at 42.4 degrees: 0.025.
- **So 0.02 is of the right size, good to a factor of two, perhaps on the high side.** The light column (0.020) is the weakest: its mean alignment gives only about 0.005. Taking the lane's number apart, more than half of it there comes from the few neighbours
  above 10^11 Msun, nearly all of it from inside about 140 kpc. I would not quote the light column by itself.

## Checked and found right

- Every number of the P1 table on both footings, ROUND's 8.2, the words as the rule is written, K1 to K6, and NOT SETTLED for the shape (better by 3.9 where 4 was needed: a near miss worth a word).
- P2: 0.19 and 0.35, alt 0.20 and 0.40; 45 to 70 per cent. P3: 0.089 and 0.036, alt 0.097 and 0.039, with their gaps. Rows that would read well are rightly given no word.
- -1.73 for the non-linear field is computed and said to be so. T5 is described correctly in DEPARTURES.md 9. Exit 0, standard axioms; the twin has 4 errors.
- No home paths, addresses, personal names or pooling; kappa is called fitted. Not checked: the reading of the figures, the KiDS redshifts and masses.
