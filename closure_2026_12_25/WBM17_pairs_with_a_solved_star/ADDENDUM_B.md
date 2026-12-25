# WBM17 addendum B, 2026-12-25: a fault in the first program, found after both passes, and its mend

**This is written after both passes were seen.** The mend cannot give the lane a stronger word than the frozen second pass gave.

## The fault

The fit compares the pairs with made-up spreads of speed, one for each of four boosts, with and without hidden stars. Each was built from its own random draws: 36 skies for weak pairs, only 6 for strong ones. That is too few. With new draws and nothing else changed (`wbm17_redraw.out`), beta of the real pairs in the second pass moves:

| | old spreads | four new sets | scatter |
|---|---|---|---|
| canonical | 0.92 | 0.65, 0.04, 0.56, 0.61 | 0.32 |
| alt | 0.06 | 0.38, 0.19, 0.24, 0.72 | 0.25 |

Made-up skies move by 0.24 and 0.21. The stated errors (0.21 to 0.27) hold none of it, since all calibration skies met the same spreads. So **no distance in errors printed by the first or the second pass may be quoted alone**, "3.7 errors from the law" of the first pass included. A quicker test (`wbm17_noise.out`) overstated the fault, because it added too much noise to the thin tails.

## The mend, fixed before the pairs are read with it

1. The same random draws for all four boosts; 200 skies for every pair, weak or strong. Chosen on made-up skies only (`wbm17_mend.out`). It holds if the typical scatter from set to set is below 0.07 on both footings; if not, more skies until it is.
2. Three independent sets of spreads for the main reading. Beta is their mean; half their span is printed.
3. Calibration skies made and fitted anew, 100 for each truth in the main reading, 40 in the rows, with the same spreads as the pairs. The scatter from set to set is added in quadrature to the errors, beside the 0.10.
4. Done for the second pass (own shapes; main and all its rows) and for the first pass (ordinary shapes; main and row 7). Rows use one set.
5. All else as in the rules and addendum A.

## Which word counts

- **The lane's word stays that of the frozen second pass: CANNOT TELL.**
- The mended reading is printed beside it, marked "after the fact". It may be quoted only with that mark.
- The blind second program is not told of this fault while it works. If it has a like fault, that is for its own notes.
