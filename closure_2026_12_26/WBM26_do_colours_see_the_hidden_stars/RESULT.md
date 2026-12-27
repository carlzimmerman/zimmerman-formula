# WBM26 result: the colours cannot count the hidden stars; found afterwards, they single out the weights WBM27 measured

2026-12-26. Rules first (9ce8a97c32). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. One program. No speed of a real pair was loaded. It tests the hidden stars of WBM21 A1, not gravity.

## 1. The word: CANNOT TELL

phi is how many of the hidden stars that the SPEEDS ask for are seen in the COLOURS (1 all, 0 none), over 44,678 pairs with RUWE under 1.10.

| weights of the hidden stars | phi, canonical | alt |
|---|---|---|
| **A1's own (old rule)** | **2.8 +- 2.5** | 2.7 +- 2.5 |
| WBM27's three zones | 1.29 +- 0.74 | 1.29 +- 0.74 |
| A1's row "heavy" | 0.98 +- 0.51 | 0.98 +- 0.49 |

Nearly all of the error is one number: how many stars have a companion too close to disturb their motion. It reddens the star just the same. I had assumed 4 per cent. With none, phi is 6.4; with 8 per cent, 1.3 (old rule). So the colours do not confirm A1's number of hidden stars, nor speak against it. Guess beforehand: 1.2 +- 0.3, THE COLOURS SEE THEM. Wrong.

**Checks.** C1 passes: planted 0.5, 1, 2 come back 0.50, 1.01, 1.93 (three tries each; the rules said five). C2 passes: A1's chances fit the colours far better on their own pairs than shuffled among pairs of like brightness (ln L higher by 415 +- 22). So **A1 points at the right pairs**, though distance, which was not held fixed, may do part of it. **C3 fails:** the three lists differ by 6 errors of the likelihood.

## 2. Found afterwards, no vote

The assumed number can be fitted. Companions too close to disturb are as common under every image quality; A1's hidden stars are not. Both fitted together (canonical; alt the same):

| weights | too close to disturb | phi | ln L behind the best | near / far / never used |
|---|---|---|---|---|
| old rule | 0.12 | 0.53 | 199 | 25 / 37 / 73 |
| **WBM27's three zones** | 0.10 | 0.55 | **0** | **0 / 0 / 0** |
| heavy | 0.11 | 0.40 | 76 | 8 / 16 / 27 |

- **The colours prefer WBM27's weights,** in each of the three lists and with each of three colour models. Companions are heavier than the old rule and lighter than the heavy row. WBM27 counted companions Gaia shows apart; this sees those it does not. The two share no star's measurement of a companion, only the relation between mass and brightness.
- **Can this method tell?** Made-up colours with a known law: the right one won in 9 of 9 (`plant.out`), by 1 to 47 in ln L over the next best, and phi came back as 0.5 to 0.8 where 0.6 was put in.
- **A doubt about A1 that stays:** phi is 1.1 in the near list, 0.6 in the far one and 0.3 in the never-used one. In the farther, fainter lists the colours see fewer hidden stars than A1 asks for. Either A1 has too many there, and then those pairs hold more of the boost than it says, or something else reddens far stars one by one (dust, metals, blends) and is booked as "too close". The 10 per cent is high enough to suspect the second; I have not set it against a survey.

## 3. What it changes

Nothing in the reading. The three-zone line of [WBM27](../WBM27_heavy_or_light_seen_apart/RESULT.md) (0.30 +- 0.25 / 0.24 +- 0.22, LEANS NEWTON) gets support for its weights from a second kind of sign, seen after the fact. The number of hidden stars still rests on the speeds alone.

**What would settle it:** a count of close doubles from repeated speeds along the line of sight (Gaia DR4 has them), for stars as far as ours.

## 4. Files

`wbm26.py` (`queue26.sh`, `made.out`, `read.out`, `wbm26.json`); afterwards `wbm26_after.py` (`after_1.out`, `after_HI1.out`, `after_2.out`), `wbm26_plant.py` (`plant.out`).
