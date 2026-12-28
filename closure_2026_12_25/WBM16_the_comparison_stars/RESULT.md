# WBM16 result: the comparison stars give no verdict, but three numbers that were guesses are now measured

2026-12-28. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Form B predicts Newton for wide pairs, so neither Newton nor hidden stars is a win for it. **WBM15's words stay as they are. The line for wide pairs stays 0.30 +- 0.25 / 0.24 +- 0.22 of the law's boost, LEANS NEWTON, FRAGILE.**

The download ended on 28 December at 13:15 UTC. The waiter started the one reading by itself; the blind second program ran once after it. 39,925 stars were read.

## Words

| part | first program | second program | word |
|---|---|---|---|
| 1. how often does noise alone bend a path? | c = 91 +- 15 half-stars; TURNS 93, MATCHED 66 | 91 +- 20; 86, 72 | **CANNOT TELL**, not fragile |
| 3. do our pairs' stars bend more often than ordinary ones? | q = 0.90 +- 0.09 | 0.91 +- 0.09 | **NO WORD:** gate G3 fails in both |
| 2 and 4 | numbers | numbers | none was planned |

**Gates.** G1, G2 and G5 pass in both. **G3 fails in both:** of 205 teachers with an acceleration in Gaia's list only 0.42 / 0.43 bend, the rules ask 0.70. **G4 fails in the first program** (middle RUWE 1.20 against 1.07 in the skies at D of 30 to 50, 1.22 against 1.14 at 50 to 100): **the skies do not fit the stars.** It passes in the second only with a factor of 2.8 on its link, fitted on the same field; without the factor it fails there too.

## Numbers

**Chance.** About 91 of 39,278 half-stars bend by noise alone, 2.3 per thousand. For whole stars 3 to 4.5 per thousand (the higher one follows the rules, which are known to read high).

**What Gaia's lists took away.** Of the truly bending field stars, share on the acceleration list:

| D | 13.8 to 20 | 20 to 30 | 30 to 50 | 50 to 100 | 100 to 200 |
|---|---|---|---|---|---|
| first / second | 0.24 / 0.23 | 0.27 / 0.33 | 0.19 / 0.20 | 0.30 / 0.32 | 0.30 / 0.30 |
| stars | 109 / 104 | 43 / 47 | 34 / 36 | 27 / 28 | 10 / 10 |

- The lists take a quarter to a third at **every** strength. WBM15 assumed nearly all of the strong bends and hardly any weak ones; I had guessed the same. Both halves of that were wrong. Two thirds of the strongly bending stars are on no list.
- Stars with a short orbit seen in positions, or an orbit from speeds, do not bend here (0.5 to 1.6 in 100, and none).

**Fast pairs and hidden stars (H, no word).**

| | first | second |
|---|---|---|
| H by the rules (known to read low) | 0.39 +- 0.07 | 0.55 +- 0.11 |
| H with the speed told (addendum A) | 0.62 +- 0.08 (counting only) | 0.86 +- 0.16 |
| U, the most that orbits of 3 to 200 years carry, by the rules | 0.40 +- 0.06 | 0.56 +- 0.10 |

The first program's row stands under "the skies do not fit the stars". The two differ through R, the fast pairs per bending fast pair (2.8 against 3.9), and R hangs on the link that G4 tests. So: **between 0.4 and 0.9 of the extra fast pairs.** WBM30, on other data, found 0.85 / 0.65.

**Strongly bending ordinary stars are too few for the record's mix of hidden stars.** Field stars with D over 30 against the same in the skies: 0.33 +- 0.04 / 0.46 +- 0.05 for the record's mix; 0.57 / 0.71 with fewer slow ones, 0.51 / 0.74 for the low mix, 0.18 / 0.27 for the high one. Foretold: 0.6. All mixes make too many. How far this reaches the hidden stars that WBM21 A1 takes off is a lane of its own.

## Rows

- Part 1: no row changes the word in either program.
- Part 3 (no vote, the gate took the word): the bright half gives 0.74 / 0.77, the faint half 1.28 / 1.25. That difference is 2.4 / 2.2 errors and is not explained.
- Part 4: line 20 gives H 0.24 / 0.37, firm bends 0.33 / 0.46, the old skies 0.40 / 0.40, four twins 0.38 / 0.53, only the gone stars really fetched 0.41 / 0.51.

Shown: of the 281 late pairs 230 could be measured, 1 / 2 bend; 6 / 3 fast ones with 0 / 1 bending. WBM15's part A with the measured chance and lists: 0.48 +- 0.23 / 0.67 +- 0.43 of the mix.

## Why G3 failed (looked at afterwards, no vote: `wbm16_after.py`)

The missed accelerations are mostly weak bends below our line, not straight stars. Their middle D is 10.7, that of stars on no list 1.4; of those under our line 49 in 100 lie above 5.99, against 6 in 100. At most 0.17 +- 0.03 of the accelerations can be straight stars. So our finder is less keen than Gaia's own, and 0.70 was asked too high. **The gate still counts as failed.** It does not touch the counts of bends themselves, which use the same finder on both sides.

## How good were the guesses?

1: right (CANNOT TELL), but c lies at TURNS, not at MATCHED. 2: wrong, see above. 3: q about 1.05 guessed, 0.90 found. 4: 0.5 guessed, 0.39 / 0.55 found.

## What it means

- The stars of our wide pairs hide about as many bending companions as ordinary stars do. That is a number, not a word.
- Hidden stars carry a large part of the fast pairs, by two kinds of data now. All of them is not shown.
- It says nothing on Newton against the law.

## Files

First program: `wbm16_run.log`, `wbm16_count.out`, `wbm16_gates.out`, `wbm16_g5.out`, `wbm16_speed_read.out`. Second: `second_program/second_run.out`. Afterwards: `wbm16_after.out`. Rules: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), [ADDENDUM_A.md](ADDENDUM_A.md), [DEPARTURES.md](DEPARTURES.md).
