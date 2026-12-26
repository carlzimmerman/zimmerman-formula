# WBM21 result: with Gaia's faint signs telling where hidden stars are, the wide pairs LEAN NEWTON, FRAGILE, in two programs. After the fact, same pairs

2026-12-26. Rules frozen first (f7de31ff64; addendum A1, dc643d9e78). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; **form B predicts Newton for wide pairs, so Newton is no win for it.**

## 1. The answer

**LEANS NEWTON, FRAGILE** (addendum A1: pairs 4 arcsec or more apart, RUWE under 1.10; 51,700 pairs, 3,964 of them under a0 on canonical, 4,705 on alt). **All six checks are met in both programs**, the first wide-pair reading with this sum where that is so.

| share of the law's boost (0 Newton, 1 the law) | canonical | alt |
|---|---|---|
| first program | 0.26 +- 0.29 | 0.21 +- 0.25 |
| second program, written blind | 0.28 +- 0.31 | 0.23 +- 0.26 |
| errors from Newton, first / second | 0.9 / 0.9 | 0.9 / 0.9 |
| errors from the law, first / second | 2.6 / 2.4 | 3.2 / 3.0 |

## 2. What it is worth

- **It is a repair made after WBM20's numbers were seen, on the same pairs. It is not new evidence and not a second vote.**
- Three passes were made on these pairs in one night, and all count. They spread by as much as the error:

| pass | first program | second program | checks |
|---|---|---|---|
| [WBM20](../WBM20_companion_census/RESULT.md), one number a set | 0.02 / 0.05 | 0.10 / 0.08 | two fail: CANNOT TELL |
| WBM21, signs, no cut | 0.37 / 0.30 | 0.46 / 0.39 | two fail in the first program: CANNOT TELL |
| **WBM21 A1, signs, clean pairs only** | **0.26 / 0.21** | **0.28 / 0.23** | **all met** |

- **A1 was declared the last pass on these pairs, whatever it said. No further pass is made.**
- The second program knew its own WBM20 number and the first two passes named on the pages, not A1's.

## 3. What was learned about hidden companions

- **Gaia's faint signs tell where they are.** The odds of a hidden star rise by a factor 1.6 from RUWE under 1.02 to 1.02 to 1.05, and by 4 at 1.05 to 1.10 (second program 1.5 and 4.1). The share of pairs with one goes from 0.12 over 0.17 to 0.30 (0.13, 0.17, 0.30). They also rise with distance and faintness, where the same companion shows less.
- **RUWE is no such sign when the partner is close by.** Of strong pairs over 10 arcsec apart 8 per cent have RUWE over 1.10, under 2 arcsec 57 per cent, and those hardly move faster. The partner's light does it. Anyone who picks clean pairs by RUWE should know this.
- With the signs in, three of the four mass scales come out at 0.97 to 1.03 (WBM20: 0.89 to 1.00), without having been asked to. The solved pairs stay 11 to 14 per cent high.
- WBM20's fault was one number for all kinds of stars. With it, its two failed checks are mended.

## 4. Rows

**No row leans to the boost, in either program.** CANNOT TELL:

- hidden stars heavier than told (0.51 / 0.43; second 0.57 / 0.48): the largest single error, as in WBM20;
- RUWE 1.02 and over (0.44 / 0.36; 0.44 / 0.37);
- second program only: heavy half, solved alone, new alone, without the old set.

Cleaner stars sit nearer Newton in both programs (first; second): RUWE under 1.05, 0.04 / 0.04; 0.12 / 0.10. Under 1.02, -0.19 / -0.13; 0.09 / 0.08. No sign on either star, -0.15 / -0.10; 0.14 / 0.12. The new pairs alone give -0.48 / -0.48 in the first program and 0.34 / 0.29 in the second, a set too small to hold the fit. One row ("near pairs only") ended with an impossible mass scale and has no vote.

## 5. Tests

- Made-up skies: Newton comes back as 0.02 / 0.03, the law as 0.99 / 0.95; second program within 0.03. With hidden stars heavier than told both programs come back low, by 0.06 to 0.17 (`a1_known21.out`, `second_program/SECOND.md`).
- Whole rehearsals: a sky with Newton gave FAVOURS NEWTON (second: LEANS NEWTON), a sky with the law FAVOURS THE BOOST in both. So the reading could have gone either way.
- **One thing left open:** in the second program strong pairs by pull alone fit badly (chance 0.001), from one step near 20 a0, where both laws say the same. Nothing was changed for it.

## 6. What would make it firmer

The weight of the hidden stars (mass ratios of companions at 3 to 100 au) is most of the error. That needs measured companions, not another fit: Gaia's visits to stars without a partner ([WBM16](../WBM16_the_comparison_stars/), downloading), pictures of the candidates, and new pairs from DR5.

## 7. Files

`wbm21_lib.py` (the fit), `wbm21_strong.py` (strong pairs), `wbm21_known.py`, `queue21.sh`, `queue21_a1.sh` (made-up skies), `wbm21_read.py` (`wbm21_read.out`, `a1_read.out`), `wbm21_why.py` (what failed). For addendum A1 set `WBM21_ANG=4`. Second program: `second_program/SECOND.md`.
