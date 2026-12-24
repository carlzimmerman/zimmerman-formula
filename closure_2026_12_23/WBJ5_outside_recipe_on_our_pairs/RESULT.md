# WBJ5 result: NO FIT, and the recipe hides a real boost: it reads 1.06 / 1.04 on our pairs, and would read little more if the law were true

**Checked again on 2026-12-23 ([WBM1](../../closure_2026_12_23/WBM1_full_map_of_wide_pairs/CORRECTIONS.md)):** the outside draft has been read in full; two corrections in [ADDENDUM_A.md](ADDENDUM_A.md); no word changes.

2026-12-23. **Information only: adopts nothing, moves no gate word, changes no registered label.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone before any program.

An outside draft ([D. Eckert, alphaXiv, December 2026](https://www.alphaxiv.org/abs/2612.gaia-wide-binaries-newtonian-gravity)) finds the pull in the weak regime to be 0.99 +- 0.055 of Newton's. Only its abstract could be read. This lane builds a recipe after that description and runs it on our pairs: free hidden-star kicks of five sizes, unrelated pairs, free eccentricities and mass scale, and one factor G on the pull below a0. **It is not a copy of theirs.**

## Numbers

| | canonical | alt |
|---|---|---|
| U: G | 1.068 +- 0.054 | 1.057 +- 0.053 |
| R: G | 1.063 +- 0.047 | 1.034 +- 0.047 |
| **both, with systematic errors** | **1.064 +- 0.064** | **1.044 +- 0.067** |
| the same recipe on made-up skies with the law's boost | 1.09 | 1.14 |
| errors above Newton / from that | +1.0 / -0.4 | +0.7 / -1.4 |
| from the outside value 0.99 +- 0.068 | 0.8 errors, AGREES | 0.6 errors, AGREES |
| does it describe the pairs? U / R | p 0.88 / **below 0.005** | p 0.89 / **below 0.005** |
| **word** | **NO FIT** | **NO FIT** |

R is not described, as in [WBJ3](../WBJ3_hidden_share_from_speeds/RESULT.md). Without that the word would be CANNOT TELL: check K2 fails, the recipe has no power here.

## Is it the recipe or the pairs?

**For the most part the recipe.** On skies made with the law's boost the pull below a0 is 1.27 / 1.30 times Newton's, and above it 1.09, so the recipe should read about 1.2. With hidden stars of the published kind it does: 1.20 / 1.23. With free kicks it reads 1.13 / 1.17 in U and 1.08 / 1.11 in R, and up to two and a half times as many kicked pairs as were put in. **The free kicks take between a quarter and three fifths of a real boost for themselves.** (`wbj5_power.py`, afterwards.)

The outside team also uses close pairs to hold the scale. Close and wide pairs fitted together (`wbj5_after.py`, afterwards) do not help here: skies with the boost still read 1.11 / 1.14 and 1.06 / 1.06; our pairs 1.045 +- 0.066 / 1.018 +- 0.067.

**What this says about the outside value: nothing certain.** Their method works pair by pair on both directions of the motion, which holds more than the speeds used here. But whoever fits kicks of free size should show what the method reads on made-up pairs that do have the boost. Their abstract gives no such number.

## With the control

[WBJ6](../WBJ6_close_pairs_control/RESULT.md) finds that this recipe is off by 4 per cent on close pairs of U and 10 per cent on those of R, both downwards. That belongs beside every G above.

## Checks

K1 passes: Newton skies give 0.98 to 0.99 with honest errors. K2 fails. Rows: every row on both footings reads CANNOT TELL, except alt with thermal eccentricities (LEANS NEWTON), and every row agrees with the outside value.

One line in `DEPARTURES.md` is too strong: the law's boost raises the pull below a0 by about a quarter, not a third.

Guess beforehand: 1.12, CANNOT TELL or a lean, AGREES.

## Files

`wbj5.py`, `wbj5_after.py`, `wbj5_power.py`, their `.out` and `.json` files, `DEPARTURES.md`; engine `wbj_mix.py` of WBJ3.
