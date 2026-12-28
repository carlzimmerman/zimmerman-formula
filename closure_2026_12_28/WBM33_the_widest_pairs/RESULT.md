# WBM33 result: the widest pairs FAVOUR NEWTON, FRAGILE, in two programs

2026-12-28. Rules first (3620ddd424), programs before the reading (5bfa516340), second program written blind. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; **form B predicts Newton for wide pairs, so Newton is no win for it.**

## 1. Newton or the law?

772 pairs 30 to 60 thousand au apart, wider than any reading of ours went, none used before. All pull with about 0.06 a0, so the law would add nearly its full boost to every one.

| share of the law's boost (0 Newton, 1 the law) | canonical | alt |
|---|---|---|
| **first program** | **0.04 +- 0.23** | **0.11 +- 0.20** |
| second program, blind | 0.11 +- 0.24 | 0.09 +- 0.22 |
| errors from Newton, first / second | 0.2 / 0.5 | 0.5 / 0.4 |
| errors from the law, first / second | 4.2 / 3.7 | 4.5 / 4.2 |
| the sum, which knows no orbit shapes, first / second | 0.05 / 0.09 | 0.09 / 0.07 |

All seven checks are met in both programs. The fit describes speeds and directions (chance 0.46 / 0.43; second 0.19 / 0.21).

**Fragile, by the letter:**

- First program: 1 of 35 rows differs, a small group (RUWE 1.05 to 1.10: -0.21 +- 0.49 / 0.11 +- 0.41), LEANS NEWTON.
- Second program: 6 of 34, all LEANS NEWTON. Masses 6 per cent lower give 0.30 / 0.25 (first program 0.24 / 0.30, still FAVOURS); the other five are parts of the list with wider errors.
- **No row in either program leans to the boost, and none says CANNOT TELL.**

**What the pairs say of themselves:** stretch of the orbits 0.75 +- 0.14 / 0.84 +- 0.14 (second 0.83 +- 0.14; 0 even, 1 thermal), near the 0.84 we had from narrower pairs. Hidden stars as many as told: log odds -0.99 +- 0.23 against -0.95 told; one kept pair in seven has one (second program one in five). Faster than 1.7 times circular: 15 pairs seen, 9.5 told, 1.7 errors by counting alone. The checks do not mind.

## 2. How it stands beside our other numbers

| | canonical | alt | errors from the law |
|---|---|---|---|
| WBM33, this page | 0.04 +- 0.23 | 0.11 +- 0.20 | 4.2 / 4.5 |
| WBM32, white dwarfs and very light stars | 0.01 +- 0.27 | 0.01 +- 0.23 | 3.7 / 4.2 |
| older line, after the fact | 0.30 +- 0.25 | 0.24 +- 0.22 | 2.8 / 3.5 |
| **all three joined** (rule of section 5, no word of its own) | **0.12 +- 0.22** | **0.12 +- 0.19** | 4.0 / 4.7 |

The joined error hardly falls, because all that is not scatter counts as shared. Two lists of fresh pairs, with different stars, separations and weak places, now give the same word.

**Different weak places:** WBM32 hangs on the masses of very light stars and on the weights of hidden stars. Here the hidden stars matter less (heavier ones move the answer by 0.12), and what matters is the law of orbit sizes and the masses of ordinary stars.

## 3. What it means

It speaks against the law **without** screening in pairs far below a0, where the boost should be nearly full. Form B has the screening and foretells Newton, so it is neither helped nor hurt.

## 4. What can still fool it

- **Masses.** There are no strong pairs in this list to set the scale. To hide the law our masses would have to be about a third too high; the narrower pairs hold the same relation to 2 to 3 per cent. A few per cent do matter: 6 per cent move the answer by 0.05 to 0.20.
- **The law of orbit sizes** is the largest single error after the scatter (0.14 / 0.12). It comes from pairs under 60 thousand au.
- **Left out:** the Galaxy's tide (1 to 2 per cent of the pull here), passing stars, pairs coming apart.
- Same telescope, same census of companions and same theory of orbits as the other readings.

## 5. What did not go to plan

- **The second program's rehearsal with the law missed its word:** 0.55 / 0.46, CANNOT TELL, where the law had been put in. The brief asked for rehearsals to pass first. The helper went on after 12 more skies with the law gave 1.00 on average (lowest 0.60) and judged it an unlucky sky. The first program's four rehearsals all fell on the right side. By that program's scatter so low a sky should come about once in 75; two of its 13 law skies came out at 0.60 or less. So a list of 772 pairs can come out half way by chance.
- **The page did not say where the orbit sizes end in the main reading.** The first program used 300 thousand au, the second chose 350. Rows from 120 to 1,000 move the answer by 0.07 at most.
- **The odds of a hidden star are in the first program's units.** The second used its own base's value, exp(-0.30) for exp(-0.95), as the brief allowed.
- G5's line was set at 3 errors, not 2.5, after a rehearsal and before the reading. It lay at 0.6 and 0.0.

**My guess before:** 0.15 +- 0.2, FAVOURS NEWTON 0.5. It came as guessed.

## Files

`wbm33_table.py` (pairs, strangers), `wbm33_lib.py` (made-up motions), `wbm33_read.py` (`wbm33_read.out`), `queue33.sh`, made-up skies `known_*.out`, `bias_can_*.out`, `rehearsal_*.out`, [second_program/SECOND.md](second_program/SECOND.md). Tables stay outside the repository. These pairs are used up: no second reading of them.
