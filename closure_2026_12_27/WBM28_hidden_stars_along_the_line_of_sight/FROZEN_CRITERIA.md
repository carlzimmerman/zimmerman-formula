# WBM28: do the hidden stars also push along the line of sight?

Written 2026-12-27, committed alone, before any difference of two line-of-sight speeds was opened. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. It tests the hidden stars of our reading, not gravity: no motion across the sky is read, and line-of-sight speeds are far too coarse to tell Newton from the law (at most one weak pair has an error under half its orbital speed).

## 1. Why

Our best reading of the wide pairs (WBM21 A1 with WBM27's weights: 0.30 +- 0.25 / 0.24 +- 0.22 of the law's boost) stands on hidden companions. Their number was fitted to the motions ACROSS the sky, the same motions that carry the answer. A hidden star pushes its host in every direction alike. So the same stars must shift the line-of-sight speed of one star of a pair against the other. Nobody here has looked.

A second number hangs on it: how many companions at 3 to 100 au slip through our cuts. It was set to 0.25 by hand; [WBM24](../../closure_2026_12_26/WBM24_how_many_slip_through/RESULT.md) counted 0.62 +- 0.19 on 17 stars. These are the ones that push hardest along the line of sight.

**Seen before writing this.** Counts and errors of the pairs, no difference of speeds. From old pages: DR4RV1 (2026-12-03) found that line-of-sight speeds of 3,698 pairs have no excess, depend strongly on the size of Gaia's errors and on shifts of the spectral lines, and that a fit with outliers ran to the edge of what it was allowed (30 per cent). In WBM7's table 18 of 1,414 pairs with a joint error under 1 km/s break its 3-error cut on the two speeds; that part of the table may have been cut before. Made-up skies foretell an error of phi of about 0.45 and of the tight share of about 0.8 of A1's.

## 2. The pairs

`wbm28_sample.py`. Pairs of the finder at 0.3 to 30 thousand au with the cuts of A1's lists (4 arcsec or more apart, both RUWE under 1.10, error of the motion under a tenth of the circular speed, no star in Gaia's lists of solved doubles, no giant or white dwarf, A_V under 0.5, parallax over error 20 or more, under 550 pc), but **without the cut on the two line-of-sight speeds**, which would remove the very pairs looked for. Joint error of the two speeds under 1 km/s: **4,300 pairs**. The change of the direction of sight between the two stars is taken out. The speed differences lie in a locked file that only `wbm28.py read` opens.

## 3. The model

`wbm28.py`. Speed difference = wide orbit (Newton, sizes even in ln a, thermal shapes) + push of a hidden star, if there is one + line shifts (four free numbers by colour, four by brightness) + Gaia's error (its scale free, and one common extra scatter). Hidden stars: WBM20's census as A1 used it, with A1's odds for each pair (RUWE, distance, brightness, separation), each companion followed on its orbit through 40 moments in 5.5 years; its push is the middle speed, weighted by light as the motion of the image is; those the finder would have refused for their motion across the sky are left out. Companions inside the census's edge (0.02 to 0.5 au) are carried inward by the same normal law, their number free within a factor 2. Unrelated pairs: a free share with a spread of 40 km/s. Differences beyond 20 km/s count as 20.

**phi** multiplies the odds of all A1's hidden stars. **phi = 1: as many as the motions across the sky ask for. phi = 0: none.**
**T** multiplies those at 3 to 100 au alone; the farther ones then have their A1 number within 30 per cent. T is turned into "share left" by the numbers of tight companions that A1's rows with 0.10, 0.25 and 0.40 ask for.

Error: half the width where ln L has fallen by 1/2, with all other numbers free, and half the range of the rows marked * in quadrature.

## 4. Checks

- **C1** made-up speeds with planted phi 0, 1, 2 (4 skies each): the mean comes back within 0.35. The same for T = 2.5 with the rest at 1 (within 1).
- **C2** at the best fit, made-up skies give the real number of pairs with a difference over 3 and over 5 joint errors within 3 errors of counting, and the real spread of the middle 68 per cent within 5 per cent. A failed C2 means that the model does not describe the speeds: NOT EVALUABLE.
- **C3** near and far half, and bright and faint half, agree within 2.5 errors each.
- **C4** the same reading with the hidden stars' chances shuffled among pairs of like error: shown, no line. It says whether A1 points at the right pairs.

## 5. Rows

Weights: WBM27's three zones*, A1's row "heavy" with its own odds*. Both stars quiet (speed error under 1.3 times that of like stars)*. Error's wings (Student, 5)*. No companions inside the census's edge*. Rounder wide orbits*. Joint error under 0.7*; under 2*. Only pairs over 1 thousand au; 10 arcsec or more apart; both stars brighter than 11 in Gaia's velocity band, where the error carries the scatter; RUWE under 1.05; companions weighted by the RUWE they would give; old lists alone; pairs outside them alone; with the solved doubles put back.

## 6. Words

- **THEY PUSH ALONG THE LINE OF SIGHT TOO:** ln L over phi = 0 is 4.5 or more, and phi is within 2 errors of 1.
- **THERE ARE FEWER / MORE:** phi is 3 errors or more from 1.
- Else **CANNOT TELL**. FRAGILE if a row changes the word. Rows without * have no part in the error.
- T gets no word: a number, and the share left it stands for, set beside 0.25 and 0.62 +- 0.19.
- The word counts only if a second program, written from this page without seeing the first one's reading, agrees.

## 7. What follows

- Nothing is read again. If T asks for another share left than 0.25, the nearest rows of A1 (0.12 / 0.26 / 0.31 of the boost for 0.10 / 0.25 / 0.40, canonical) say what that does to our number, as in WBM24.
- If there are FEWER, part of the fast motions across the sky is not the work of hidden stars, and A1 takes off too much: our reading would be too low. If there are as many, its main support has been seen in a second way.

## 8. What it cannot say

These pairs are bright and near (middle 200 pc, G 11 and 12); the weak pairs of the reading are fainter. Shifts of spectral lines and Gaia's error scale are fitted from the same speeds. A1's odds already know RUWE. Pairs under 15 arcsec may share light in the spectra.

## 9. My guess

phi 1.0 +- 0.5, T 1.5 +- 1. CANNOT TELL (0.5), THEY PUSH TOO (0.4), FEWER or MORE (0.1).
