# WBJ6 result: no false boost among close pairs; the recipe finds a false lack instead: STRAINED near, FAILS far, both FRAGILE

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** the row with published hidden stars now has its errors ([ADDENDUM_A.md](ADDENDUM_A.md)); no word changes.

2026-12-23. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Rules: `FROZEN_CRITERIA.md`, committed alone before any program.

Pairs 300 to 2,000 au apart pull on each other far above a0. Newton, the law and every rival say the same there. Whatever a recipe finds "new" among them is its own error.

## Numbers

| | cU: 14,863 pairs inside 250 pc | cR: 10,940 pairs at 250 to 500 pc |
|---|---|---|
| **pull beyond 1 kAU against inside it (truth: 1)** | **0.956 +- 0.021** | **0.900 +- 0.032** |
| **word** | **CONTROL STRAINED, FRAGILE** (2.1 errors) | **CONTROL FAILS, FRAGILE** (3.1 errors) |
| step at 0.55 / at 1.4 kAU | 0.967 / 0.950 (both clean) | 0.872 fails / 1.013 clean |
| thermal eccentricities | 0.927, strained | 0.865, fails |
| pairs above 1.41 left out | 0.972, clean | 0.901, strained |
| does the recipe describe the pairs? | yes, p 0.43 | yes, p 0.54 |
| slope of the eccentricities | e^1.56 | e^1.71 |
| mass scale | 1.047 | 1.013 |
| share with a hidden star of the published kind | 0.21 | 0.48 |

- **There is no false boost.** What the wide pairs show above Newton is not a fault that the close pairs share.
- **The recipe is not good to better than 4 per cent near and 10 per cent far,** and it errs downwards. In the far sample the fit takes nine pairs in ten to be kicked a little (0.1 to 0.2 km/s); such small kicks look like noise, and the step soaks up the rest. With hidden stars of the published kind the same step is 0.96 near and 0.95 far (afterwards, no error computed).
- **The hidden-star shares of the wide pairs return here:** 0.21 and 0.48 among close pairs, 0.25 and 0.46 among wide ones (WBJ3). Other pairs, other separations, the same step with distance. So the difference between the two samples belongs to the distance, not to weak pull.
- The mass scale lies 1 to 5 per cent above 1, the eccentricities rise steeper than thermal, in line with what was known.

## Checks

K1 passes: made-up skies give 0.989 and 0.994 with honest errors. 24 random starts find the same best points (WBJ3's `wbj_starts.py`).

Guess beforehand: CLEAN near, STRAINED or FAILS far.

## Files

`wbj6.py`, `.out` and `.json` files, `DEPARTURES.md`; engine `wbj_mix.py` of WBJ3; catalogues of DR4SX1 and DR4UX1.
