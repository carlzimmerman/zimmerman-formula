# WBM21: the wide pairs again, with Gaia's faint signs telling where the hidden companions are

Written 2026-12-25, committed alone, before this fit was run on any pair under 6 a0. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## 1. Why, and what it is worth

[WBM20](../WBM20_companion_census/FROZEN_CRITERIA.md) gave every pair of a set the same factor on its chance of a hidden star. Its reading failed two of its own checks. The reason was looked for in strong pairs only (over 6 a0), where Newton and the law agree: **pairs whose stars show faint signs of a companion (RUWE) move faster than the others by up to 15 errors**, and WBM20 had no place for that.

**This is a repair, made after WBM20's numbers were seen (first program: 0.02 and 0.05 of the boost), on the same pairs. It is not new evidence and not a second vote.** What it can do: say whether the reading still stands once the checks are met. WBM20's own word stays as it was read.

## 2. What changes

Everything is WBM20's (pairs, sum, census, tables, cuts), but for the hidden stars:

    odds of a hidden star = the census's odds x exp(a_set + r_sign + (d1 + d2_sign) ln(distance/250 pc) + d3 brightness/2)

- r_sign: worse RUWE of the two stars, 1.00 to 1.02 (zero), to 1.05, to 1.10, to 1.40. Distance and brightness (fainter star) because the same companion shows less in a far, faint star.
- Odds, not shares, so that no share passes one.
- The fast pairs (1.9 to 2.6 times circular) are counted by set, sign and distance (180, 300 pc), Poisson, with one common error of 35 per cent a set for the mix of orbits. Sum and count are fitted together.

RUWE is a property of each star's own path on the sky, not of the pair's speed. **The form was chosen on strong pairs alone** (`wbm21_strong.out`, all forms tried are in it): with it the signs, brightness, distance and mass leave at most 2 errors there, and three of the four mass scales come out at 0.98 to 1.01 (WBM20: 0.85 to 1.0).

Tried and dropped before this page: 48 free numbers (too high by 0.15 to 0.5 on made-up skies), and shares multiplied instead of odds (too high by 0.3 to 0.5).

## 3. Error

WBM20's pieces, read anew with this fit: scatter of beta on 24 made-up skies a truth; half the difference between KEEP 0.10 and 0.40, shorter and longer orbits, mass ratios over 0.3 and under 0.4, stability 0.35 and 0.10, steeper and flatter counts, errors squared times 1.68 and 1.00, cuts at 1.5 and 2.0; half the range over orbit shapes; largest miss on known answers; floor 0.05. **New:** half the range over the forms signs + distance, the same with d2, and the full one.

## 4. Checks

G1 to G5 as in WBM20 (made-up skies within 0.12; fit describes the pairs; strong pairs do not care about their errors, 2.5 errors; near and far agree; the three sets agree). **G6, new:** strong pairs in thirds of RUWE, brightness, distance and mass leave no mean over 3 errors. A failed check: CANNOT TELL.

G3 and G6 were met by strong pairs when the form was chosen, so they are weak checks here; G2, G4 and G5 are real ones.

## 5. Words

As WBM20: FAVOURS (within 2 errors of one, 3 or more from the other, on both footings), LEANS (2 to 3), CANNOT TELL; FRAGILE if a row differs. Rows: WBM20's, and the signs forms; RUWE under 1.05; under 1.02; 1.02 and over. The forms "one factor a set" and "signs only" are shown, no vote.

**However strong the word, it is quoted as "after the fact, same pairs".** It may stand beside WBM20's only when a second program, written from this page and WBM20's, agrees.

## 6. Made-up skies before the reading

Skies in which the signs carry hidden stars as in the real strong pairs: Newton comes back as 0.00 / 0.02 and the law as 0.99 / 1.00 (canonical / alt, 24 skies each); one sky scatters by 0.11 / 0.09 (WBM20: 0.19 / 0.17). With hidden stars heavier than told: -0.07 for Newton, 0.85 for the law (WBM20's fit on the same skies: -0.3, 0.6). Two whole rehearsals: a sky with Newton gave FAVOURS NEWTON (4.7 / 5.0 errors from the law), a sky with the law gave FAVOURS THE BOOST (4.3 / 5.5 errors from Newton). So this reading can go either way.

## 7. My guess

-0.1 +- 0.25 on both: LEANS NEWTON (0.4), FAVOURS NEWTON (0.35), CANNOT TELL (0.25).
