# WBM31 result: the bends do not settle how many close hidden stars are left. CANNOT TELL

2026-12-28. Rules first (b30d0e5e7a), programs and checks on made-up stars before the reading (e311f77bed). **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Form B predicts Newton for wide pairs, so Newton is no win for it. **The line for wide pairs stays 0.30 +- 0.25 / 0.24 +- 0.22 of the law's boost, LEANS NEWTON, FRAGILE.** One program.

## 1. The question

Our best reading (WBM21 A1) takes hidden stars off. It assumes that a quarter (KEEP = 0.25) of the companions at 3 to 100 au that the census foretells are still in our lists. Such companions bend their star's path. How many bends are there?

## 2. The answer

**K_A1 = 0.09 +- 0.09 (fit 0.02, rows 0.08). CANNOT TELL:** check C3 failed, and rows change the word (FRAGILE).

| | K, RUWE under 1.4 | K_A1, in A1's clean pairs |
|---|---|---|
| **main: stars of our near pairs** | 0.11 +- 0.03 | **0.09 +- 0.02** |
| link to RUWE without its factor of 2.8 * | 0.05 | 0.04 |
| measured weights (WBM23) * | 0.14 | 0.11 |
| orbits shorter / longer * | 0.11 / 0.13 | 0.09 / 0.11 |
| only steps from 20 on * | 0.11 | 0.09 |
| bright half / faint half * | 0.07 / 0.26 | 0.06 / 0.21 |
| ordinary stars (field) | 0.23 +- 0.03 | 0.18 |
| record's population | 0.22 | 0.17 |
| chance as TURNS / as MATCHED has it | 0.11 / 0.12 | 0.09 / 0.10 |
| firm bends only | 0.11 | 0.09 |

Seen in 14,210 stars, by step of D from 13.8, 20, 30, 50, 100, 200: 77, 18, 7, 9, 3, 1. By chance: 46, 7, 1, 0, 0, 0. If all the census's companions were left there would be 70, 69, 72, 55, 10, 0 more.

**Checks.** C1 met: planted 0, 0.25, 1 come back as 0.00, 0.25, 1.00. C2 met (0.20). C4 met: another star-maker gives the same number of strong bends to 1 per cent. **C3 not met:** pairs and field differ by 3.4 errors.

**Why C3 fails, probably:** our pairs passed cuts the field did not, and the model knows only some of them (a third star beside them, radial speeds that differ, Gaia's smaller lists). D over 20 is seen in 2.7 of a thousand pair stars and in 4.6 of a thousand field stars. Not shown; the check counts as failed.

## 3. What can be said

- **Every row, and the field too, lies below 0.25.** The census foretells far more close companions than bend. None of the rows asks for more than A1 takes.
- **That does not show that A1 takes off too many.** A1 fits its own odds on top of KEEP. Counted with those odds (looked at afterwards, `wbm31_after.out`, no vote), its hidden stars fit the bends in its own near clean pairs:

| near clean pairs | bends seen, less chance | A1 main says | row few | row many |
|---|---|---|---|---|
| 6,454 slow ones | 7 +- 8 | 10 | 7 | 11 |
| 192 faster than 1.2 times circular | 13.5 +- 4 | 7 | 5 | 8 |

- The three rows differ by 1.9 in ln L. **The bends cannot choose between KEEP 0.10 and 0.40** once the odds are fitted anew. So they cannot move the line.
- The faster pairs bend about twice as often as A1 says (1.7 errors), all of it in weak bends of D 13.8 to 20: 12 seen where 4 are expected. Companions a little farther out than A1's would do that. Seen afterwards, a hint only.

Shown, no vote: A1's stored rows read at K_A1 give 0.12 canonical (0.12 to 0.21) and 0.10 alt (0.10 to 0.17); with WBM27's shift 0.16 and 0.13. This is no new reading.

## 4. How it fits with the rest

| | share left at 3 to 100 au |
|---|---|
| A1, set by hand | 0.25 |
| WBM24, doubles others found | 0.62 +- 0.19; the farther ones 0.38 +- 0.14; second way 0.23 +- 0.15 |
| **here, bends of our own stars** | **0.09 +- 0.09** |

This lane points down, WBM24 up. The number of hidden stars stays OPEN.

A mistake in the reading's last shown line is mended in `wbm31_after.py`: for fast pairs it used A1's share before the pair's speed is known. It had no vote.

## 5. The guess

K 0.45 and K_A1 0.3 guessed, 0.11 and 0.09 found: too high by a factor of three to four. CANNOT TELL was guessed right, for another reason.

## 6. What would settle it

Not another count of these bends. A second program would test the K of this lane, not lift C3. Sharp images of the fast pairs see companions beyond 60 au, where the bends are blind. Files: `wbm31_known.out`, `wbm31_read.out`, `wbm31_after.out`, [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), [DEPARTURES.md](DEPARTURES.md).
