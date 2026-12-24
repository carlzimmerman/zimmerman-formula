# WBM9 result: weighing the stars by colour too changes almost nothing for the weak pairs: CANNOT TELL, and the two readings still disagree

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first.
**Not new evidence:** the 20,472 pairs of WBM2, WBM3 and WBM5, and the colour effect among strong pairs was seen before.

## Numbers

| share of the law's boost (0 Newton, 1 the law) | canonical | alt |
|---|---|---|
| (a) the fit, corrected masses | 0.20 +- 0.28 | 0.13 +- 0.24 |
| errors from Newton / from the law | +0.8 / -2.9: LEANS NEWTON | +0.6 / -3.6 |
| (b) weak against matched strong pairs, tails balanced | 0.65 +- 0.29 | 0.54 +- 0.25 |
| errors from Newton / from the law | +2.2 / -1.2: LEANS TO THE BOOST | +2.1 / -1.9 |
| difference (b) - (a), its own error | 0.44 +- 0.15 | 0.41 +- 0.13 |
| without any correction, (a) / (b) | 0.14 / 0.58 | 0.14 / 0.52 |

**Do the two readings agree? NO** (about 3 errors of made-up skies). **Lane word: CANNOT TELL.** No voting row gives another lane word. Words per reading come from both footings together. They do change: with published orbit shapes the match reads FAVOURS THE BOOST and the fit CANNOT TELL.

## The colour effect is real, but it is not what divides the readings

- **At the same brightness redder stars move faster where the pull is strong:** b0 = 1.15 +- 0.18, b1 = 0.60 +- 0.11 (alt 1.16, 0.58). A star of MG 7 that is 0.1 mag too red acts 12 per cent heavier. The close lists, fitted apart, say the same: 0.87 +- 0.09 and 0.19 +- 0.06.
- **It sits in the fainter pairs.** One slope for all: 1.49 +- 0.18 per mag where the brighter star is fainter than MG 4.5, -0.04 +- 0.19 where it is brighter (6 errors apart; evolved stars there may cancel it, not tested).
- **Our two numbers are too simple.** Near alone gives 0.65 and 0.21, far alone 1.97 and 1.16, about 4 errors apart. Swapping them moves the answers by 0.05 to 0.14.
- **Our masses are also off in brightness:** fainter stars act 4 per cent heavier per magnitude (6 errors). As a third number it changes nothing here.
- **The tails were not the cause.** Balancing them lowers WBM5's match only from 0.66 to 0.58 (alt 0.57 to 0.52).

## Mass or a hidden companion? CANNOT TELL

- All parts of the speed spread move by the same factor (0.72, 0.72, 0.77, 0.78, 0.68, 0.72 per mag from slow to fast), as a mass does. But the pattern of planted companions fits only 2.3 / 2.8 worse in chi2; the line was 4. A companion also adds its own mass, so it looks much like a mass error.
- The slope is larger for high RUWE (+0.49 +- 0.25 / +0.55 +- 0.25) and misshapen images (+0.79 +- 0.41 / +0.79 +- 0.44). That points to companions, at 2 errors, with several splits tried. Separation, change of motion and dust show nothing clear.
- From general knowledge, no source on disk: metals should give about 0.6 to 0.9 per mag, dust about 0.4, companions more (1.2 in our planted ones). 1.5 for fainter stars is much for metals alone.
- **For the weak pairs it hardly matters:** planted companions, wrongly "corrected" as mass, move either reading by less than 0.03.

## What does divide them (afterwards, no vote, 11 ways tried)

**How many strong pairs each weak pair is compared with.** Always balanced in the same way, the share is 0.64 / 0.52 with the 3 nearest, 0.48 / 0.44 with 10, 0.43 / 0.40 with 100, and 0.33 / 0.31 with all strong pairs (0.31 +- 0.10 / 0.21 +- 0.08 lower than with 3).
With squares and products balanced too it is 0.38 / 0.34. The 3 nearest use the fewest strong pairs, worth about 1,600 near and 2,600 far. So part of WBM5's lean rests on which strong pairs were picked; made-up skies do that only at the level of 2 to 3 errors, and the cause is not known.
With all strong pairs (a voting row) both readings read LEANS NEWTON. They then differ by 0.13 +- 0.11 on canonical, which agrees, and by 0.20 +- 0.09 on alt, which just does not.

**Do not quote 0.33 alone:** it is one of many ways, looked into after the answer. All of them lie between Newton and the law, 0.3 to 0.7, with errors of 0.24 to 0.33.

## Checks

C1 to C5 pass. Planted mass errors come back (0.94 to 1.01 for 1.0) and both readings then lie within 0.15 errors of the truth, with Newton and with the law. With nothing planted the correction is zero (0.02 +- 0.02). Means and tail shares agree after weighting. The two gravities lie 3.5 to 4.2 errors apart.
Planted companions are called MASS in 1 and 2 of 48 skies, planted masses are recognised in only 30 and 23 of 48. Strong and weak pairs were kept apart by the old masses; with the correction taken from pairs above 8 a0 only, nothing changes.

## What could still fool it

Orbit shapes, more than all else (published ones add 0.35 to 0.4 to both). The form of the correction for faint stars: 6 near pairs, faint ones, have their mass changed by a factor of 2 or more, and 7 per cent of the near pairs by more than a third. Hidden stars.

Guess beforehand: slope 0.7, match falls to 0.4, the readings agree, CANNOT TELL. The word was right; the slope is larger, and the match did not fall.

Files: `wbm9_lib.py`, `wbm9_check.py`, `wbm9_strong.py`, `wbm9_real.py`, afterwards `wbm9_after.py`, outputs beside them, `DEPARTURES.md`. Skies in `_external_data/wbm9/`.

## Second program (`wbm9_second.py`, by the checker, after the reading, no vote, statistical errors only)

- **Redness goes with speed among strong pairs:** ln speed changes by +0.30 +- 0.10 (near) and +0.46 +- 0.14 (far) per mag of colour excess in both stars, 0.6 to 0.9 in ln mass, nearly all of it from the fainter star. Same sign as above, somewhat smaller: here brightness is taken out at the same time.
- **The fall with the number of partners is there too:** canonical 0.64, 0.53, 0.50, 0.34 with 3, 10, 100 and 300 partners; alt 0.57, 0.50, 0.46, 0.32. Each step is within the errors.
- **No partners at all, but a smooth middle line through all strong pairs:** share 0.46 +- 0.17 / 0.42 +- 0.14 with all five properties, 0.17 +- 0.16 / 0.19 +- 0.13 with none. Leaving out one property at a time moves it by 0.07 at most (canonical), 0.10 (alt). No single property is behind the clash; it is all of them together, and mostly in the far sample.
- These shares are read on the scale of WBM5's skies for 3 partners, so for other ways only the direction counts, not the exact value.
