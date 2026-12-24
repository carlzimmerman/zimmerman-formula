# WBM13, second program: the never-used pairs show the gap too, and it does not go away without the double-looking pairs

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled (written canonical / alt).
Same pairs as WBM2 to WBM12, so **no new evidence** for or against a boost. Form B predicts Newton for wide pairs, so Newton is no win for it.
Written blind from `FROZEN_CRITERIA.md`. No other file of the lane was opened, no result of the first program was seen.

| part | word by the frozen rules | numbers |
|---|---|---|
| A | **THE DOUBLES ARE THE FAST ONES** (but red pairs that are not doubles are fast too, see below) | R1 - R0 = +0.337 +- 0.021, R1 - R2 = +0.231 +- 0.024, R2 - R0 = +0.108 +- 0.014 |
| B | **IT IS THERE** | 0.63 +- 0.17 / 0.54 +- 0.14 |
| C | **IT IS THERE**, FRAGILE | 0.37 +- 0.13 / 0.35 +- 0.09 |
| D | fit LEANS NEWTON, matched LEANS THE BOOST; lane: **CANNOT TELL** | fit 0.32 +- 0.30 / 0.25 +- 0.25; matched 0.69 +- 0.31 / 0.60 +- 0.26 |

## My sign of a double

- A robust line gives each star's colour excess from its partner's (with a bend, and with both brightnesses). r is what is left.
- **Mirror:** among stars whose partner looks normal I count those standing out by r to the red and to the blue. Too many on the red side are doubles. This gives the chance p for each star. No population of stars goes into it.
- **The hump is there.** Stars at r = 0.22 to 0.30, red side against blue side: 404 to 9 (MG 6 to 7), 628 to 48 (MG 7 to 8), 1,119 to 183 (MG 8 to 9). Between it and the line there are clearly fewer. Beyond MG 9 the blue side is well filled too, and the sign is weak.
- Showing doubles, mean p: 4 to 7 in 100 stars at MG 4 to 10.
- **Left out** (p of the pair above 0.2): 14 per cent of the old near, 12 of the old far, 17 of the never-used pairs. That is about half of what the rules say theirs leaves out.
- The rule's own wording (chance above 0.2 that a hidden star reddens a star by more than 0.03), taken from the weights of my skies, leaves out 17, 17 and 30 per cent. It is a row below.

## My skies

- Hidden stars from the record's population, with Gaia's checks. For each pair they are chosen by how well their reddening fits the leftovers of both stars, with the mirrored blue side as the noise.
- How many doubles show is fitted to the colours. They ask for few middling ones (reddening 0.03 to 0.2) at MG 4 to 8, and at MG 8 to 10 for two to three times as many strong ones as the population has.
- With hidden stars placed blindly, the strong pairs' level is +0.077, +0.112, +0.109, against WBM11's +0.086, +0.104, +0.106.
- 64 skies of each law for the main rows, 40 for the others.

## Tests before the real pairs (`power.out`, `partA_foretell.out`, `words.out`)

- **The reader works.** Newton skies read as -0.03 to +0.04, law skies as 0.95 to 1.04, by both readings.
- **Hidden stars placed by colour, read with blind skies, open a gap.** The rules say the same, but with larger numbers:

| | mine | the rules |
|---|---|---|
| old pairs, all | 0.15 / 0.11 | 0.19 / 0.16 |
| never-used, all | 0.22 / 0.18 | 0.32 / 0.25 |
| all three, double-looking left out | 0.07 / 0.05 (rule's wording 0.05 / 0.04) | 0.02 at most |
| never-used, double-looking left out | 0.11 / 0.08 (rule's wording 0.07 / 0.06) | 0.02 at most |

- Part A foretold: R1 - R0 = +0.28, R2 - R0 = +0.02. With blind skies 0 and 0.

## A. Strong pairs

ln of the middle speed over the same pairs' skies without hidden stars. In brackets what my skies foretell.

| list | R1 (doubles) | R2 (red, partner red too) | R0 (not red) |
|---|---|---|---|
| old near | +0.282 +- 0.042 (0.288) | +0.044 +- 0.028 (0.051) | +0.008 +- 0.020 (0.041) |
| old far | +0.394 +- 0.036 (0.355) | **+0.168 +- 0.041** (0.056) | +0.046 +- 0.013 (0.048) |
| never used | +0.413 +- 0.027 (0.339) | **+0.183 +- 0.015** (0.080) | +0.058 +- 0.009 (0.062) |
| pairs | 1,291 | 3,216 | 13,493 |

- The doubles are fast by roughly the foretold amount (+0.34 against +0.28).
- **Red pairs that do not look double are fast as well:** +0.108 +- 0.014 over R0, 7.5 errors, foretold +0.02. Not so in the old near list (+0.035 +- 0.034).
- Pairs that are not red stand where the hidden stars put them in two lists of three. The old near ones are 1.6 errors lower.
- With the rule's wording as the sign: R1 - R0 +0.326 +- 0.019, R1 - R2 +0.223 +- 0.022, R2 - R0 +0.100 +- 0.015. Same word.

## B. Never-used pairs, all

| pairs, skies | fit | matched | gap | word |
|---|---|---|---|---|
| **never used, main** | 0.25 / 0.24 | 0.88 / 0.79 | **0.63 +- 0.17 / 0.54 +- 0.14** | **IT IS THERE** |
| never used, blind | 0.42 / 0.40 | 1.28 / 1.12 | 0.86 +- 0.15 / 0.73 +- 0.12 | IT IS THERE |
| old, main | 0.27 / 0.25 | 0.66 / 0.54 | 0.39 +- 0.16 / 0.29 +- 0.11 | CANNOT TELL |
| old, blind | 0.40 / 0.38 | 0.90 / 0.75 | 0.50 +- 0.16 / 0.37 +- 0.11 | IT IS THERE |
| all three, main | 0.27 / 0.25 | 0.73 / 0.64 | 0.47 +- 0.12 / 0.39 +- 0.09 | IT IS THERE |

- The old pairs with blind skies come close to WBM11's numbers (fit 0.44 / 0.37, matched 0.92 / 0.79, gap 0.48 / 0.41).
- Hidden stars placed by colour take 0.23 / 0.19 off the never-used gap, as foretold (0.22 / 0.18). **Most of it stays.**

## C. All three lists without the double-looking pairs

| row | fit | matched | gap | word |
|---|---|---|---|---|
| **main** | 0.32 / 0.25 | 0.69 / 0.60 | **0.37 +- 0.13 / 0.35 +- 0.09** | **IT IS THERE** |
| chance limit 0.5 | 0.30 / 0.26 | 0.75 / 0.64 | 0.45 +- 0.12 / 0.38 +- 0.08 | same |
| no star more than 0.05 too red | 0.53 / 0.48 | 0.92 / 0.82 | 0.38 +- 0.14 / 0.35 +- 0.10 | same |
| both RUWE below 1.05 as well | 0.42 / 0.35 | 0.76 / 0.67 | 0.34 +- 0.13 / 0.32 +- 0.09 | same |
| both stars beyond MG 4 as well | 0.27 / 0.21 | 0.72 / 0.63 | 0.45 +- 0.14 / 0.41 +- 0.10 | same |
| skies `more` | 0.29 / 0.25 | 0.70 / 0.59 | 0.41 +- 0.11 / 0.34 +- 0.09 | same |
| skies `fewer` | 0.30 / 0.25 | 0.69 / 0.60 | 0.39 +- 0.09 / 0.35 +- 0.08 | same |
| skies `blind` | 0.39 / 0.33 | 0.83 / 0.74 | 0.44 +- 0.12 / 0.40 +- 0.09 | same |
| the rule's wording as the sign | 0.26 / 0.25 | 0.67 / 0.57 | 0.41 +- 0.12 / 0.32 +- 0.09 | same |
| **old lists alone** | 0.32 / 0.25 | 0.54 / 0.43 | 0.22 +- 0.17 / 0.18 +- 0.12 | **CANNOT TELL** |
| never-used list alone | 0.33 / 0.27 | 0.99 / 0.87 | 0.66 +- 0.16 / 0.60 +- 0.14 | same |

- FRAGILE because of one row, the old lists alone. There the gap shrinks by 0.16 +- 0.08 / 0.11 +- 0.07 with my sign, but only by 0.02 +- 0.10 / 0.04 +- 0.09 with the rule's wording. So this is no safe sign that the doubles made it.
- In all three lists together it shrinks by 0.10 +- 0.07 / 0.04 +- 0.05: no clear change. In the never-used ones it grows by 0.03 +- 0.12 / 0.06 +- 0.09.
- List by list, gap: old near 0.03 +- 0.24 / 0.02 +- 0.19, old far 0.31 +- 0.20 / 0.30 +- 0.14, never used 0.66 +- 0.16 / 0.60 +- 0.14.
- The errors hold: resampling the real pairs gives 0.12 / 0.09 (`resample.out`).
- **Canonical is close to the line:** 2.9 errors, 2.5 needed.

## D. The weak pairs without the double-looking ones

| reading | canonical | alt | word |
|---|---|---|---|
| fit | 0.32 +- 0.30 (1.1 errors from Newton, 2.3 from the law) | 0.25 +- 0.25 (1.0, 3.0) | LEANS NEWTON |
| matched | 0.69 +- 0.31 (2.2, 1.0) | 0.60 +- 0.26 (2.4, 1.6) | LEANS THE BOOST |

The errors hold statistics (fit 0.18 / 0.15, matched 0.21 / 0.16), the registered ones (0.19 / 0.15) and half the spread of the first eight rows (fit 0.14 / 0.13, matched 0.12 / 0.13).
**The lane's word: CANNOT TELL**, because the readings point opposite ways and because C says IT IS THERE.

## What is wrong or misleading in the rules

1. **The words of A hide the second finding.** REDNESS ITSELF needs R1 - R2 below 2 errors, so "both" has no word. Both is what the pairs show. The skies treat redness shared by two partners as harmless to speed, and it is not. Two possible reasons, neither tested here: such stars are heavier than their light tells (metal-rich stars are), or both stars of the pair are doubles, which a sign built on the difference of partners cannot see. **It does not look like the cause of the gap:** without any star more than 0.05 too red the gap stays (0.38 / 0.35).
2. **"Double-looking" says too much.** With the rule's wording, in my skies, 30 per cent of the never-used pairs go, but only 17 per cent stand out by the mirror. For three quarters of the far and never-used pairs the chance is above 0.2 before any colour is asked. So among faint stars the limit also leaves out pairs that cannot be cleared. "Not cleared" would be the right words.
3. **"0.02 at most" does not come back.** In my skies the cut leaves 0.04 to 0.07, in the never-used pairs 0.06 to 0.11.
4. **IT IS NOT THERE does not mean absent.** With no gap at all the word comes only half the time. With a third of the old gap present it still comes in 37 (B) and 16 (C) of 100 cases.
5. **LEANS is cheap.** If the truth lay half way, one of the four words for a side would come in about 72 of 100 cases. D shows it: the same pairs lean both ways.
6. **C is not a fresh test for the old pairs.** Their gap was known. What is new is the never-used part, and it carries only a third (canonical) to two fifths (alt) of the weight.
7. "A star's own scatter is only 0.009 to 0.015" can be seen directly only for partners of nearly equal brightness. Over all pairs what is left has a width of 0.03 to 0.04 at MG 5 to 9. For most pairs the sign is weaker than that line sounds.
8. The rules ask no error for the change of the gap when pairs are taken out. That is the number the question needs.

## Where my program differs from the rules, or may be weak

- One weight per list for both readings, so that no gap comes from unlike weights. The never-used list has the near list's registered errors, as in WBM7. Distance unit in its matching: 50 pc. Partners more than 3 units away are not used, as in WBM5.
- The row "another seed of the colour model" is replaced by "the rule's wording as the sign". `more` and `fewer` change only hidden stars that do not show.
- Pull limit of A: 4 times the canonical a0. The differences are averages over the lists. As one heap R1 - R0 is +0.334 and R2 - R0 +0.114.
- Hidden stars that redden by 0.03 to 0.1 at MG 5 to 8 sit at the lowest number my fit allows (a tenth of the population's).
- The fit for the share of doubles used 5,000 pairs from each list. It was still moving by up to 10 per cent in its thinnest cell when it stopped.

## In one sentence

The doubles are fast, but they do not explain why our two readings disagree: the gap is there in pairs in which it had never been looked for, and it stays when the double-looking pairs are taken out.

Files: `base.py`, `sign.py`, `hidden.py`, `dress.py`, `readings.py`, `stats.py`, `power.py`, `words.py`, `whoisout.py` (before the real pairs), `partA.py`, `read_real.py` (the reading), `resample.py` (afterwards); outputs beside them. Arrays in `_external_data/wbm13/second/`.
