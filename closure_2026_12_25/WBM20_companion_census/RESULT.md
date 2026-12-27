# WBM20 result: a graded catalogue of wide pairs and their companions, and all pairs read with it. CANNOT TELL

2026-12-26. Rules frozen first (23aa0e12c1). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## 1. The answer

**CANNOT TELL, in both programs, because the same two checks fail in both.**

| share of the law's boost (0 Newton, 1 the law) | canonical | alt |
|---|---|---|
| first program | 0.02 +- 0.37 | 0.05 +- 0.28 |
| second program, written blind | 0.10 +- 0.41 | 0.08 +- 0.31 |
| errors from the law, first / second | 2.6 / 2.2 | 3.5 / 3.0 |

By distance alone both would say LEANS NEWTON. But **the fit does not describe the pairs (G2) and strong pairs with large and small errors disagree (G3, 2.3 to 3.5 errors)**. Strong pairs are those where Newton and the law say the same, so the fault is in our picture of the hidden stars. What the fault is, and a repair, is [WBM21](../WBM21_hidden_share_by_sign/FROZEN_CRITERIA.md).

## 2. The catalogue

Wide pairs from Gaia DR4 within 550 pc, 2 to 30 thousand au apart, **nothing thrown out at first**: 57,249 pairs. Every star of these and of our earlier lists, 223,192 in all, was looked up for signs of a companion:

| grade | stars | what it means |
|---|---|---|
| confirmed | 11,361 | a third star seen (7,471) or an orbit solved by Gaia (3,891) |
| strong sign, no companion on record in our lists | 5,147 | RUWE over 1.4, a double image, a motion that changed between DR3 and DR4, or a bent path; 338 show two or more |
| weak sign | 19,316 | RUWE 1.2 to 1.4, a slightly double image, a small change of motion, too bright for its colour beside its partner, or in Gaia's own list of suspects |
| no sign | 187,368 | |

Chance companions: 1 or 2 found where 7,737 real ones are, so chance plays no part.

Pairs under a0 that enter the reading: 4,147 (canonical) and 4,941 (alt); 3,379 and 4,047 of them have no sign on either star.

**The 5,147 are candidates by our signs, not discoveries.** They were not checked against the literature, and the list is not published here.

## 3. What the companions say

- **Seen beyond 100 au, companions follow one simple law** (2,261 around 79,746 stars; both programs: seen over foretold 0.92 to 1.04). Nearer, far fewer are left in our lists than that law asks for.
- **How many tight ones are left is not known.** Signs that do not use speed give anything from 0 to about half: motion changes 0 to 0.12 (first program), 0.14 to 0.51 (second), bends 0.07 to 0.54. The fast pairs ask for 0.2 to 0.4. The reading used 0.25, with 0.10 and 0.40 as its error.
- **The pairs hold 1.4 to 2.1 times (first program) or 2.1 to 3.2 times (second) more hidden stars than the census foretells.**
- **Gaia's faint signs are real** (found after the reading, `wbm20_why.out`): strong pairs with no sign on either star have a mean sum 1.21 times Newton's, with a weak sign 1.57; with RUWE 1.2 to 1.4, 1.64.

## 4. Rows

None leans to the boost but one ("heavy half", first program, 0.76 / 0.65). CANNOT TELL: heavier hidden stars (0.49 / 0.42), no slope with mass (0.54 / 0.45), new pairs alone (first program). The weight of the hidden stars is the largest single error (0.27 / 0.17). All rows: `wbm20_read.out`, `second_program/second_read.out`.

On made-up skies with other kinds of hidden stars than the fit was told, Newton comes back between -0.26 and 0.18 and the law between 0.64 and 1.24; with all masses 8 per cent too small, Newton comes back as 0.36 (`known20.out`).

## 5. Said before and withdrawn

- While the rules were being written, a good forecast of the fast pairs was reported (3.9 and 5.1 per cent). It used a rough speed limit. With the real one it fell short: 2.6 and 3.2 per cent against 3.7 and 5.1 seen.
- "Motion changes and bends agree that nine in ten tight companions are missing" held at one threshold only.

Both were put right in the rules before any real sum was formed.

## 6. Files

Catalogue: `wbm20_find.py`, `wbm20_census.py`, `wbm20_grade.py`. Population and what Gaia shows: `wbm20_fit.py`, `wbm20_hide.py`, `wbm20_left.py`, `wbm20_checks.py`. Reading: `wbm20_pop.py`, `wbm20_read.py`. Second program: `second_program/SECOND.md`. The sum itself: [WBM18](../WBM18_a_reading_without_orbit_shapes/README.md). Tables stay outside the repository.

**Added 2026-12-26:** the repair is done, see [WBM21](../WBM21_hidden_share_by_sign/RESULT.md): LEANS NEWTON, FRAGILE, after the fact and on the same pairs. This page's own word stays CANNOT TELL.

**Added 2026-12-26, about the log.** Eight starts that failed at once, from a command written wrongly, left 40 lines of error text in `known20.out`. They were cut when the log was committed again with this result, and the page did not say so. No run that gave an answer was cut, no such line changed, and no number on this page is touched. The log with them is in commit a14255a389, which stayed on Carl's computer and is not in the public copy. Found by the [audit by Astra 63](../../astra_63_push/claude_sabotage_events/EVENTS.md).

**Added 2026-12-26, after [WBM22](../../closure_2026_12_26/WBM22_are_the_candidates_known/RESULT.md).** Of the 338 stars with two or more strong signs 27 are known doubles in other catalogues and 37 are on lists of candidates. 72 have a second star of their own in Gaia DR4 within 1.5 arcsec that moves along with them; the search for third stars used here was too strict for overlapping images and missed them. "No companion on record in our lists" means these lists only. No number of this page's reading changes.
