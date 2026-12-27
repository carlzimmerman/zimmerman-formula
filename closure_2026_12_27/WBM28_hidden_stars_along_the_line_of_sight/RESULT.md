# WBM28 result: no word. Both programs run away on hot stars; without them there is room for A1's hidden stars, but the sign is weak

2026-12-27. Rules first (41770a2af6), departure D1 (6572c649cf). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. It tests the hidden stars of our best reading (WBM21 A1), not gravity.

phi = hidden stars seen in the speeds ALONG the line of sight, over those A1 asks for from the motions ACROSS the sky. 1: as many. 0: none.

## 1. The frozen reading: no word

| 4,300 pairs | phi | ln L over none | over as many as A1's | by its own numbers |
|---|---|---|---|---|
| first program | 4.2 +- 1.0, the end of its range | 21.7 | 8.1 | THERE ARE MORE, FRAGILE |
| second program, blind | 9.9 +- 5.1, its range ends at 12 | 19.1 | 11.2 | THEY PUSH TOO, FRAGILE, only because its error is so wide |

The rules count a word only if both programs agree. They do not, and both numbers are absurd: four to ten times the hidden stars that the motions across the sky allow. **What they share is that something other than A1's hidden stars makes large speed differences.**

- C1 (made-up skies): failed as written in the first program, see `DEPARTURES.md`; it reads about 0.3 too high. Met in the second.
- C2: met in both. It could not catch this; phi is free to fill whatever is there. The second program says so.
- C3: met in the first, where phi sits at the end of its range; **failed in the second** (near and far halves 3.5 errors apart).
- **C4 shows the fault:** in the first program A1's chances fit no better than the same chances shuffled among pairs of like error (ln L 3 +- 5); in the second, shuffled chances still give phi 2 to 6.
- My guess: 1.0 +- 0.5, CANNOT TELL. The number was wrong.

## 2. Found afterwards, no vote: hot stars

Differences over 1.5 km/s and 4 errors, against made-up skies with phi = 1 (`where.out`):

| bluer star of the pair | pairs | found | expected |
|---|---|---|---|
| **BP-RP under 0.6** | 464 | **63** | 10 |
| 0.6 and redder | 3,836 | 20 | 64 |

Stars bluer than 0.6 are hotter than the Sun and often spin fast. Broad lines give poor speeds, and Gaia's stated error falls short there. I should have cut them beforehand. Everything fitted anew without them (error of the fit alone; ln L over none):

| pairs without a hot star | first program | second program, blind to the first |
|---|---|---|
| **both redder than 0.6** (3,836) | **1.30 +- 0.53** (6.9) | **1.30 +- 0.58** (6.2) |
| both redder than 0.7 (3,133) | 1.0 +- 0.5 (4.1) | 0.50 +- 0.43 (1.0) |
| both redder than 0.8 (2,082) | 1.5 +- 0.9 (9.0) | 0.4 +- 0.8 (0.3) |
| 0.6, both speeds quiet (3,140) | 1.3 +- 0.6 (6.9) | 0.39 +- 0.35 (1.0) |
| 0.6, heavier hidden stars | 0.6 +- 0.3 (3.4) | not run |
| 0.6, errors with long wings | 0.4 +- 0.5 (1.0) | not run |

- **The first line looks like a success and should not be sold as one.** With all starred rows in the error the first program has 1.3 +- 0.8. The blind program loses the sign as soon as the cut is stricter.
- Made-up skies on these pairs: none planted comes back 0.26 +- 0.11 in the first program and 0.15 +- 0.06 in the second, as many as A1's as 1.14 +- 0.19 and 1.04 +- 0.24. In the first, one of 12 empty skies reaches 6.2 over none, close to the real 6.9.
- A1's own chances hardly beat shuffled ones: by 2.6 +- 2.1 in ln L in the first program (3 of 40 shuffles do as well), by 4 to 8 pair by pair in the second. Shuffled ones give phi 0.5 to 1.0 there. So most of the sign does not need A1's choice of pairs.
- The made-up skies have twice as many pairs beyond 5 errors as the real ones (42 +- 6 for 25; second program 37 for 18, where C2 fails). The blind program finds this misfit in the best measured pairs, even with no hidden star put in: the assumed noise or the wide orbits are too broad there.

**The blind program's own word for these rows: CANNOT TELL.** I agree. As many hidden stars as A1 asks for fit; none at all, or a quarter, can hardly be excluded.

## 3. The companions that slip through

T = tight companions (3 to 100 au) over A1's number: 1.2 +- 1.4 and 1.5 +- 1.4 without hot stars. The share in use (0.25) and WBM24's 0.62 +- 0.19 both fit. **It decides nothing.**

## 4. What it changes

- **Nothing is read again.** The line stays 0.30 +- 0.25 / 0.24 +- 0.22 of the law's boost, LEANS NEWTON, FRAGILE.
- **A1's number of hidden stars is not contradicted along the line of sight, nor confirmed.** I had hoped for the second support this lane was built for; it is not there.
- **The doubt from the colours stays open.** [WBM29](../WBM29_are_the_red_stars_close_doubles/RESULT.md) sees about a quarter of A1's hidden stars where the colours are good.
- **For any later use of Gaia's line-of-sight speeds:** leave out stars bluer than BP-RP 0.6, from the start.
- What would settle it: more pairs, or the longer series of Gaia's next release.

## 5. What it cannot say

These pairs are bright and near (middle 200 pc); the weak pairs of the reading are fainter. One error scale is fitted for all stars. The shifts of spectral lines are fitted from the same speeds. No line-of-sight speed here tells Newton from the law. The cut on hot stars came after seeing where the excess sat; the second program was asked for its colour rows by name, without a number or a reason, before it opened the real speeds.

## 6. Files

`wbm28_sample.py`, `wbm28.py`, `wbm28_read.py` (frozen reading: `read.out`, `wbm28_read.json`), `plants_sum.*` and `DEPARTURES.md` (C1), `wbm28_after.py` (`after.out`), `wbm28_where.py` (`where.out`), `wbm28_cool.py` (`cool.out`, `coolplants.out`), `second_program/`. Star tables stay outside the repository.
