# WBM11 result: neither Gaia's errors nor hidden stars explain why the two readings disagree. The clash STAYS. What makes the pairs fast is still open

2026-12-24. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first; departures: `DEPARTURES.md`.
**Not new evidence** for or against a boost: the same pairs as WBM2 to WBM10. Form B predicts Newton for wide pairs, so Newton is no win for it.

| part | question | word |
|---|---|---|
| A | Are Gaia's errors of motion too small? | **CANNOT TELL**, FRAGILE |
| B | Do hidden stars, as Gaia lets them through, make the level? | **NOT AS PREDICTED** |
| C | Do the two readings agree once both are in the skies? | **IT STAYS**: no. No row changes it |
| C | The weak pairs by the fit | **CANNOT TELL**, FRAGILE |

## A. The errors

Too small errors would push the motions along the long axis of Gaia's error ellipse. Read once, in 45,444 pairs never used before with a pull above 4 a0. k^2 is the factor on the squared error; the parallaxes ask for 1.17.

| | k^2 |
|---|---|
| from directions, both lists | **1.68 +- 0.37** (wide 2.20 +- 0.61, close 1.39 +- 0.46) |
| from the rise of the speeds | **2.71 +- 0.31** |
| directions, no red star | 1.08 +- 0.48 |
| directions, both RUWE below 1.05 | 1.69 +- 0.39 |
| directions, large ratios only | 1.63 +- 0.35 |
| directions, slower than 1.4 times circular | 1.00 +- 0.35 |
| directions, Newton's speeds in the made-up pairs | 1.66 +- 0.36 |

- The directions ask for less than the speeds, by 2.1 errors; the rule wanted 2.5. They are 1.4 errors above the parallaxes. The null (across the diagonal) is clean: +0.5 and -0.4 errors.
- Two rows (no red star; slower pairs) say NOT THE ERRORS.
- No fixed extra error in the parallaxes either: their spread is 1.04 to 1.09 of the stated one for wide pairs, at every size of the error (`wbm11_floor.out`). For close pairs 2 to 4 arcsec apart it is 1.15 to 1.47.

## B. The hidden stars

ln of the middle speed over made-up pairs without hidden stars; pull above 4 a0; nothing tuned.

| list | real | predicted | with fewer / more hidden stars |
|---|---|---|---|
| old wide, near | +0.038 +- 0.013 | +0.086 | +0.057 / +0.159 |
| old wide, far | +0.071 +- 0.009 | +0.104 | +0.067 / +0.187 |
| old close, near | +0.052 +- 0.007 | +0.053 | +0.034 / +0.106 |
| old close, far | +0.056 +- 0.008 | +0.094 | +0.051 / +0.165 |
| new wide | +0.137 +- 0.006 | +0.106 | +0.066 / +0.193 |
| new close | +0.119 +- 0.005 | +0.090 | +0.055 / +0.167 |

- The size is right on average (real minus predicted -0.010), but the lists miss by up to 0.05, and for the old near wide pairs the prediction is 2.3 times too large. By the rule: NOT AS PREDICTED.
- The real new lists are twice as fast as the old ones; the prediction hardly tells them apart.
- Red pairs are fast, as they should be, but only a quarter (old pairs) to six tenths (new pairs) as much as predicted.
- Unseen mass matters. WBM5's skies had hidden stars that add speed but no mass.

## C. The weak pairs, once more

64 skies of each law, with hidden stars as in B and errors times k. Made-up skies read as if real come back at 0.02 (Newton) and 1.06 to 1.08 (the law).

| skies | matched minus fit, canonical / alt | the fit |
|---|---|---|
| **main** (k^2 = 1.17) | **0.48 +- 0.16 / 0.41 +- 0.14** | **0.44 +- 0.27 / 0.37 +- 0.24** |
| k^2 from directions, 1.68 | 0.47 +- 0.17 / 0.39 +- 0.12 | 0.42 / 0.36 |
| k^2 from speeds, 2.71 | 0.50 +- 0.18 / 0.41 +- 0.14 | 0.37 / 0.31 |
| more hidden stars | 0.56 +- 0.17 / 0.45 +- 0.10 | 0.53 / 0.44 |
| fewer | 0.50 +- 0.15 / 0.43 +- 0.12 | 0.36 / 0.31 |
| none | 0.47 +- 0.16 / 0.38 +- 0.11 | 0.22 / 0.21 |

- **The clash is as large as before** (0.52 / 0.40), whatever is put in.
- **The fit moves with the hidden stars:** from 0.22 without any to 0.53 with many (canonical). With half that range added, as the rules ask, the main row stands 1.5 errors from Newton and 1.8 / 2.4 from the law: CANNOT TELL. Without the addition it would read LEANS NEWTON.

## Found afterwards, no vote

- **Why the clash stays** (`wbm11_left.out`): in the old far pairs the rise is +0.073 +- 0.015 per factor e of the ratio. With hidden stars in the skies it is +0.074, with errors 1.6 times the stated ones still +0.063. Their ratios are a few per cent; no sensible noise shows there. The rise WBM10 found in the old pairs is made neither by the errors nor by hidden stars as modelled here.
- **What it follows** (`wbm11_driver.out`). The ratio is error x distance x sqrt(separation / mass). Taken apart:

| slope of ln speed per factor e | error | distance | separation | mass |
|---|---|---|---|---|
| old wide, near | -0.011 +- 0.025 | +0.080 +- 0.025 | -0.073 +- 0.044 | -0.097 +- 0.051 |
| old wide, far | +0.026 +- 0.018 | +0.059 +- 0.044 | -0.004 +- 0.039 | **-0.146 +- 0.036** |
| old close | +0.036 +- 0.011 | +0.010 +- 0.014 | +0.010 +- 0.011 | -0.024 +- 0.015 |
| new wide | +0.022 +- 0.015 | +0.064 +- 0.019 | +0.004 +- 0.028 | -0.033 +- 0.020 |

  Too small errors would give 1 : 1 : 0.5 : -0.5. They do not stand so. In the old far pairs **light pairs are too fast**, in others more distant ones. So "the ratio" is probably not one cause but several. Light stars weighed too light would do the first; I have not tested it.
- **In the new pairs the rise sits partly in red stars:** k^2 from speeds 2.71 for all, 1.93 +- 0.21 without red ones, 1.68 +- 0.24 for the bluer half (`wbm11_who.out`).

## The second program

Written blind from the rules by a separate agent (`second_program/`; it read only the rules and the raw columns).

| | first program | second program |
|---|---|---|
| A, k^2 from directions | 1.68 +- 0.37 | 0.60 +- 0.34 (its first way); 1.13 +- 0.30 (its second way, written after seeing the first) |
| A, k^2 from speeds | 2.71 +- 0.31 | 2.50 +- 0.26 |
| A, word | CANNOT TELL | NOT THE ERRORS by the letter, FRAGILE; its own honest word CANNOT TELL |
| B, word | NOT AS PREDICTED | NOT AS PREDICTED |
| B, real minus predicted | -0.010 on average, up to 0.049 | -0.008 on average, up to 0.047 |

- **It does not trust its own word for A, and says why:** on made-up pairs with hidden stars its first way reads 0.4 where 1.17 was planted and 0.6 where 2.5 was (3 skies). Its second way reads 1.0 and 1.9; the real 1.13 then stands for about 1.4 +- 0.5.
- **It asked whether mine has the same fault. It has little of it** (`wbm11_bias.out`): planted 1.17, 1.69, 2.5, 3.5 with hidden stars come back as 1.04, 1.55, 2.48, 3.83 (wide) and 1.03, 1.50, 2.46, 3.36 (close). Allowing for it, 1.68 becomes 1.81 +- 0.34. The word stays CANNOT TELL.
- So both lean to errors a little larger than stated, not as large as the speeds ask, and neither can settle it.
- **B in more detail, from the second program:** false motion makes 70 to 75 per cent of the predicted level, unseen mass the rest. No binary fraction, spread of periods or RUWE limit it tried fits all six lists. Real red pairs are much faster than others (far: 0.25 against 0.06); it suspects their masses or their share of hidden stars.
- **Its complaints about my rules, which I accept:** the words of A should have been tried on pairs with hidden stars first; the mean in B lets misses cancel (without signs it is 0.03); "red" had no number.

## What follows

- **WBM10's explanation is weaker than I made it.** Taking out the rise as strong pairs show it brings the weak pairs to Newton (-0.17 / -0.10). But when the two likely causes are put into the skies, the pairs do not follow. So "the error of motion did it" is not shown, and the matched comparison is not explained away. It is not a lean to the boost either, as long as strong pairs show the same trouble.
- **How to quote the wide pairs now:** our two readings disagree by 0.4 to 0.5 of the boost for a reason we do not know. The fit gives 0.44 +- 0.31 / 0.37 +- 0.27 with hidden stars that have mass, spread of the rows counted. No answer.
- The joint word of WBM1, LEANS NEWTON, FRAGILE, stands as the word of its rules. Its skies had hidden stars without mass; with mass the lean is gone.
- **Next:** the masses of the light stars. They can be tested on close pairs whose orbits are measured.

My guess beforehand: A right (1.68, CANNOT TELL). B: "the level or most of it", wrong by the letter. C: "shrinks but does not go"; it did not even shrink.

Files: `wbm11_lib.py`, `_slip`, `_need`, `wbm11.py` (parts A and B), `wbm11_weak.py`, `wbm11_C.py` (part C), `_power`, `_axis`, `_slip_try`, `_need_try` (tests before), `_bias`, `_who`, `_floor`, `_left`, `_driver`, `_slow_row` (afterwards), outputs beside them. Skies in `_external_data/wbm11/`.
