# WBM11: what makes less sharply measured pairs too fast?

2026-12-24. Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED. kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Form B predicts Newton for wide pairs, so Newton is no win for it.

## Question

Pairs with a strong pull, where every law here gives Newton, move too fast: by about 6 per cent, and more where Gaia's error of motion is large against the orbital speed (WBM10, corrected). Why? And do the two readings of the weak pairs, the fit and the matched comparison, agree once the cause is in the made-up skies?

## Part A. The rise: are Gaia's errors too small?

**The idea.** Gaia's error of motion is an ellipse on the sky, set by how it scanned. Orbits and hidden stars know nothing of it. If the errors are too small by a factor k, the extra motion must lie along the long axis.

- Pairs: WBM7's never-used pairs above 4 a0 canonical, 16,571 wide and 28,873 close. The old lists are measured too sharply for this test.
- Number: k^2 from T = sum of w cos 2 phi, phi between relative motion and long axis, weights and curve from made-up pairs (`wbm11_lib.py`), scaled speeds from the real old pairs with errors below 1 per cent. The part that orbits lined up with the pair would make is taken off. Error: the larger of 40 made-up versions and 200 resamplings. Wide and close are put together by their errors (about 0.26 in k^2).
- Beside it: the k^2 the SPEEDS ask for: middle speed in steps of the ratio, one free level for each list, hidden stars as in part B (`wbm11_need.py`). Error from made-up pairs of that k. These speeds are known; the directions are not.
- 1.17 is what the parallaxes ask for ((1.08)^2, WBM7).

**Words:**
- ERRORS TOO SMALL: k^2 from directions 2.5 or more errors above 1.17, and within 2 errors (of the difference) of the speeds'.
- NOT THE ERRORS: 2.5 or more errors below the speeds', and within 2 errors of 1.17.
- CANNOT TELL: else.

FRAGILE if one of these gives another word: no red star; both RUWE below 1.05; ratio above 7 per cent only; slower than 1.4 times circular only; Newton's speeds in place of the real ones; wide alone; close alone.
**Null:** the same sum with sin 2 phi must be within 2.5 errors of 0 in both lists, else no word.

## Part B. The level: hidden stars as Gaia lets them through

The skies used so far give every pair the same chance of a hidden star, false motion only. Here (`wbm11_slip.py`): the record's population (DR4RW1, central; fixed on 5 December without any speed of a pair) and Gaia's response to it; caught if RUWE > 1.4, seen double, or seen as a star of its own. New: false motion from the same fitted path, **the unseen mass**, which makes the orbit faster than the light tells, and the colour.

Number: middle speed of the strong pairs of all six lists over made-up pairs without hidden stars, real against predicted. Nothing is tuned. **Not blind:** I know the levels of the old and new close pairs (about 0.05 and 0.11), and had two predictions (0.06, 0.09) before writing this.

- HIDDEN STARS MAKE THE LEVEL: mean of real minus predicted below 0.02, none above 0.04.
- THEY MAKE PART OF IT: predicted between 0.5 and 1.5 times real in every list.
- NOT AS PREDICTED: else.

Shown: the record's population with more and with fewer hidden stars; red and not red pairs.

## Part C. The weak pairs, once more

Old pairs (20,472). WBM5's skies without hidden stars get, pair by pair, hidden stars as in B and noise as in A (`wbm11_weak.py`), 64 skies of each law. k^2 = the weighted mean of directions and speeds if A says ERRORS TOO SMALL; else 1.17.
Read: the frozen fit and the steps of WBM10's walk.

- **THE CLASH IS GONE:** matched (3 nearest, WBM5) minus fit is within 2 errors of 0 on both footings. **IT STAYS:** 2.5 or more errors on both. Else CANNOT TELL. (Before: 0.52 +- 0.14 / 0.40 +- 0.12.)
- The share of the boost by the fit, in WBM5's words (LEANS at 2, FAVOURS at 3 errors, both footings). The shift between the rows below is added to the error as half its range.
- Rows: k^2 from directions alone; from speeds alone; 1.17; more, fewer and no hidden stars. FRAGILE if a row changes a word.

Same pairs as ever: no new evidence for or against a boost, only a test of the reading.

## Checks passed before this file (made-up pairs only)

Planted k^2 of 1, 1.17, 1.56, 2.25 and 4 come back from directions, on average within 0.2, and an extra motion alike in all directions leaves it at 1 (`wbm11_power.out`); the angles are right from Gaia's own numbers on, and wrong if the correlation is turned round (`wbm11_axis.out`); planted k^2 come back from speeds, up to 0.17 high at 1 (`wbm11_made_up.out`);
the motions give back the stored speeds (`wbm11_check.out`); made-up skies come back at 0.1 +- 0.2 and 1.15 +- 0.24.

## My guess

A: k^2 near 1.6, CANNOT TELL. B: hidden stars make the level or most of it. C: the clash shrinks but does not go.
A second program will be written blind from this file.
