# WBM13 rules, fixed before any reading: the wide pairs without the stars that look double

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. The pairs are those of WBM2 to WBM12: whatever comes out is **no new evidence** for or against a boost. Form B predicts Newton for wide pairs, so Newton is no win for it.

## Why

Our two readings of the weak pairs (pull below a0) disagree by 0.48 +- 0.16 / 0.41 +- 0.14 of the law's boost (WBM11): the fit of the pull curve gives less than the comparison of weak pairs with their most alike strong pairs. WBM12 found, afterwards, that red stars look like two stars seen as one, and that our made-up skies place hidden stars without asking the colours.

**Known beforehand.** WBM12 wrote that a reading without red stars is not on the record. **That was too strong:** WBM9 left out pairs with a star odder than 0.10 mag to either side, as a row. The gap stayed: 0.43 +- 0.18 / 0.35 +- 0.15. Its skies had hidden stars without mass, placed without colour. WBM7 fitted the never-used pairs, all (0.13 / 0.14) and without red stars (0.16 / 0.10). **Never read: the never-used pairs by the matched comparison, so whether they show the gap is unknown.**

## Found before this file, from colours alone (no speed read)

- **The two stars of a pair share their redness** (rank correlation 0.58 to 0.86 for MG 4.5 to 8.5), as common metals, dust or distance make them. A star's own scatter, once its partner is known, is only 0.009 to 0.015 mag at MG 5 to 9.
- **So a star redder than its partner allows is a double.** Such stars make a separate hump where two equal stars seen as one must lie (0.27 to 0.30 mag at MG 6.5 to 7.5; 0.295 expected), with a near-empty valley before it. The sign is known from others (over-bright partners in wide pairs, the "lobster diagram": Hartman, Lepine and Medan 2022, arXiv 2205.13715); using it on made-up skies for this test is ours.
- Only about half of the stars more than 0.1 too red are doubles by this sign. In the others the partner is red as well. **WBM12's sentence holds for half of them only.**
- `wbm13_model.py` fits this to 47,788 pairs: shared redness, own noise, odd colours (say nothing), and how many stars hide another, by brightness and mass ratio. Showing doubles: 6 to 9 in 100 stars at MG 6 to 8, 12 to 14 in 100 beyond MG 9, whatever population one starts from. Planted shares come back within about 0.02.

## Skies

Start: skies without hidden stars (WBM5's for the old lists; new ones by WBM7's engine for the never-used list). Pair by pair hidden stars are drawn as the colours of both stars allow, with orbits that pass Gaia's checks, false motion and mass as in WBM11 (`wbm13_dress.py`). 96 skies of Newton and of each law. **`main`** is this. `blind`: as WBM11, colours not asked. `more`, `fewer`: more, fewer hidden stars that do not show. The reader gives back WBM11's numbers (0.44 / 0.37, 0.92 / 0.79).

**What made-up skies foretell** (`wbm13_power.py`): hidden stars placed by colour, read with skies that do not know it, open a gap by themselves: **0.19 / 0.16 in the old pairs, 0.32 / 0.25 in the never-used ones.** Without the double-looking pairs it is 0.02 at most.

**Double-looking pair:** probability above 0.2 that a hidden star reddens one of its stars by more than 0.03 mag. That leaves out about a quarter of the old and a third of the never-used pairs.

## A. Strong pairs: which red pairs are fast?

Pull above 4 a0, both stars beyond MG 4, three wide lists. R1: a star more than 0.1 too red, probability above 0.8. R2: a star more than 0.1 too red, probability below 0.2 (partner red too). R0: no star more than 0.05 too red, probability below 0.2. Number: ln of the middle speed over the same pairs' skies without hidden stars; differences of groups.
Foretold: R1 - R0 = +0.32, R2 - R0 = +0.01, each +- 0.015.

- **THE DOUBLES ARE THE FAST ONES:** R1 - R0 and R1 - R2 both 2.5 or more errors above 0.
- **REDNESS ITSELF:** R2 - R0 2.5 or more errors above 0 and R1 - R2 below 2 errors. **CANNOT TELL:** else.

## B. Do the never-used pairs show the gap? (blind)

All of them, skies `main`. Gap = matched minus fit, in shares of the boost; error from the skies (expected 0.18 / 0.13). **IT IS THERE:** 2.5 or more errors above 0 on both footings. **IT IS NOT THERE:** less than 1 error from 0 on both. **CANNOT TELL:** else. Beside it: the same with `blind` skies, foretold +0.32 / +0.25 if hidden stars are all there is; the old pairs with `main` skies.

## C. Does the gap go without the double-looking pairs?

All three lists together (each with its own partners), skies `main`, expected error 0.13 / 0.10. Words of B.
Rows: probability limit 0.5 instead of 0.2; WBM12's own cut (no star more than 0.05 too red); both RUWE below 1.05 as well; both stars beyond MG 4 as well; skies `more`, `fewer`, `blind`; another seed of the colour model; old lists alone; never-used list alone. **FRAGILE** if a row gives another word.

## D. The weak pairs without the double-looking ones

Same pairs and skies as C. Share by the fit and by the matched comparison, registered systematic errors included (fully shared among the lists), half the spread of C's first eight rows added in squares. For each reading: **FAVOURS NEWTON / THE BOOST:** within 2 errors of one, 3 or more from the other, on both footings; **LEANS:** 2 instead of 3; else **CANNOT TELL**.
**The lane's word** is the fit's word if both readings point the same way and C does not say IT IS THERE; else CANNOT TELL. Such a word replaces nothing: same pairs, and orbit shapes published by others would add 0.3 to 0.4 to both readings (WBM9); they are not varied here.

## Order

This file is committed alone. Then A, B, C, D, each read once. A second program is written blind from this file by a separate agent, with its own sign of a double and its own matching, before it sees any result.

## Guess

A: THE DOUBLES ARE THE FAST ONES. B: 0.1 to 0.3, CANNOT TELL. C: about 0.2 to 0.3, CANNOT TELL. D: fit 0.3, matched 0.5, CANNOT TELL.
