# WBM30: do the too fast pairs bend, as hidden stars must make them?

Written 2026-12-27, committed alone, before any change of motion was opened by this lane. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Form B predicts Newton for wide pairs, so Newton is no win for it. It tests the hidden stars of our reading, not gravity.

## 1. Why

Our best reading of the wide pairs (WBM21 A1 with WBM27's weights: 0.30 +- 0.25 / 0.24 +- 0.22 of the law's boost) stands on one belief: **pairs faster than any bound orbit are fast because one of their stars hides a companion.** A1 counts the hidden stars by those pairs. No one has seen the companions there. How many hidden stars there are is open since [WBM28](../WBM28_hidden_stars_along_the_line_of_sight/RESULT.md) and [WBM29](../WBM29_are_the_red_stars_close_doubles/RESULT.md).

A companion that makes a pair that fast must circle close, within some 80 au (middle 30 au in A1's own population). Such a companion also **bends** its star's path: the motion Gaia measures over 34 months (third release) then differs from that over 66 months (fourth). This shows without anything being assumed about gravity between the two wide stars.

**Used before, and how.** WBJ4 counted changes over 3, 4 and 5 errors in all pairs (1.7 and 1.8 per cent; FEWER THAN ASSUMED for the population of that time). WBM20 set its "share left" of 0.25 partly by them (they alone asked for 0.12, 0.06 and 0). WBM6 found changes over 2 widths in 9.2 / 5.1 per cent of fast pairs against 1.3 / 1.6 of slow twins, before the cuts of A1, and noted that its made-up hidden stars asked for far more. **No lane used changes below three errors, and none asked it of the pairs that A1 reads.** So the rough answer for large changes was known to me: fewer than the first populations asked for.

**Seen before writing this:** counts, errors and speeds of the pairs, not their changes. Made-up skies: with a hidden star in every fast pair, "none" is worse by 24 and 30 in ln L; with none, "all" is worse by 9.3 and 9.7.

## 2. The pairs

`wbm30_sample.py`. A1's clean pairs (4 arcsec or more apart, both RUWE under 1.10) for which WBJ4's tables hold both motions: 6,908 near and 12,186 far (250 pc), 2 to 30 thousand au. Speed across the sky over the circular speed, from A1's own table:

| | under 1.2 "slow" | 1.2 to 1.7 "middle" | 1.7 and over "fast" |
|---|---|---|---|
| near / far | 6,711 / 11,694 | 156 / 425 | 41 / 67 |

The measured quantity: change of the motion of star 1 against star 2, third minus fourth release, frame corrected, with its stated error (WBJ4). It lies in a locked file that only `wbm30.py read` opens.

## 3. The model

`wbm30.py`. Change = error + bend of a hidden star, if there is one.

- **Error**: Gaia's stated one times a free scale for each of five steps of the fainter star's magnitude, a free factor for the far list, a free slope with RUWE, and free wings (Student).
- **Hidden stars**: WBM20's population as A1 used it, each companion followed through both spans. A pair's companions are weighted by three things: A1's number of them, whether they leave the star's RUWE where Gaia has it, and whether with their push the pair would have the speed seen (wide orbit after Newton, error of the speed).
- **phi**: how many times A1's odds of a hidden star fit the SLOW pairs. **psi**: share of the FAST pairs that hide such a star; A1 asks for 1.00. **psi of the middle pairs**: A1 asks for 0.69 with Newton, 0.37 if the law's boost held for all of them (its upper limit).
- The error is fitted on the slow pairs, together with phi, and carried to the fast ones.

phi and psi count only companions that bend enough to be seen, within some 60 au. For farther ones the test is blind; it takes their number from A1's population.

Error of a number: half the width where ln L has fallen by 1/2, and half the range of the rows marked *, in quadrature.

## 4. Checks

- **C1** made-up changes with known answers (phi 0, 0.5, 1; psi 0, 0.5, 1; 8 skies each): means come back within 0.15 (phi 0.20).
- **C2** at the best fit, the numbers of slow pairs with a change over 2, 3 and 4 errors lie within 3 counting errors of made-up skies, and the middle 68 per cent within 3 per cent. If it fails, the error model does not describe the changes: NOT EVALUABLE.
- **C3** near and far agree within 2.5 errors, in phi and in psi.
- **C4** twins: each fast pair is given the change of slow pairs alike in magnitude, distance and RUWE (20 draws). psi must then come out within 2.5 errors of the share that phi gives slow pairs. It says that a bend read in the fast pairs is theirs, not a trait of such stars.

## 5. Rows

WBM27's three zones of weights*. A1's row "heavy" with its own odds*. A1's rows "few" and "many" (share left 0.10 and 0.40)*. RUWE climbs less (1.0) and more (2.5)*. No weight by RUWE beyond the cut*. Wings as two bell curves*. Both stars taken one by one*. Fast from 1.9 on; fast from 1.5 on. RUWE under 1.05. Separation over 10 arcsec. Without pairs whose change is over 5 errors. Only companions within 10 au, 10 to 40 au, over 40 au in the fast pairs (which orbits fit best).

## 6. Words

For the fast pairs (the main word):

- **THEY BEND AS A1 ASKS:** ln L over psi = 0 is 4.5 or more, and psi = 1 is worse than the best by less than 2.
- **SOME BEND, FEWER THAN A1 ASKS:** ln L over psi = 0 is 4.5 or more, and psi = 1 is worse by 4.5 or more.
- **THEY DO NOT BEND:** psi = 1 is worse by 4.5 or more, and ln L over psi = 0 is under 2.
- Else **CANNOT TELL**.

For the slow pairs the same four with phi for psi, and **MORE** if phi is over 1 and phi = 1 is worse by 4.5 or more. The middle pairs get no word: a number. FRAGILE if a row marked * changes the word. The word counts only if a second program, written from this page without seeing the first one's reading, agrees.

## 7. What follows

- Nothing is read again: no speed of a pair enters but to sort it as slow, middle or fast.
- **They bend as A1 asks:** the belief under our reading has been seen for the first time.
- **They do not bend, or few do:** then most fast pairs are not made by the close companions A1 puts there. Either their companions are farther out (over 60 au) and heavier than the population says, or something else makes them fast. A1 then takes off a push of the wrong kind, and our 0.3 is worth less than its error says; in which direction it errs is not known from this test.
- phi says how many hidden stars sit unnoticed in the slow pairs, where they shift our number.

## 8. What it cannot say

It cannot tell Newton from the law. It is blind to companions beyond some 60 to 100 au. Gaia's third release is part of the fourth; the error of the change is known only through these same pairs. The population's orbits, weights and RUWE are taken from WBM20.

## 9. My guess

psi 0.5 +- 0.2: SOME BEND, FEWER THAN A1 ASKS (0.45), CANNOT TELL (0.3), THEY BEND AS A1 ASKS (0.2), THEY DO NOT (0.05). phi 0.5.
