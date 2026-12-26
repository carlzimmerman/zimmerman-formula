# WBM24 addendum A1, rules: the same count with the motion rule left out, because the made-up skies carry that rule already

Written 2026-12-26, after the first count and its diagnosis, before the marks of the larger group were looked at. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## What the first count said

KEEP 0.13 +- 0.09 (3 of 350 known tight companions left), but **check K1 failed: only 33 per cent of the controls are in the census list, 40 were asked for. So KEEP is NOT MEASURED** by the frozen page, and that stays its answer.

## What the diagnosis showed (`wbm24_why.py`)

- **The reason given in WBM20 for the losses is wrong for these stars.** Stars with a tight companion are in our star table as often as the controls (both wide stars there: 302 of 352, controls 75 of 95). Gaia does give them a parallax.
- They fall at the pair finder's **motion rule**: 24 per cent pass it, 67 per cent of the controls. The hidden star swings its host, and the wide pair looks too fast to be bound. The rule on parallaxes treats both alike (62 and 65 per cent).
- **WBM20's made-up skies carry the motion rule themselves** (`sky20`: a pair refused by it is drawn anew). KEEP is what is lost besides. My first count put the motion rule into KEEP and so counted it twice.
- The frozen page said that no real speed would be read. The diagnosis did look at how many of these catalogue pairs pass the motion rule and at the middle of their motion over its limit. No reading of the pairs was made with it.

## The count now

1. Systems as before, more than 15 degrees from the plane (the finder's own limit; the first page said 10).
2. **S'** = share of the tight ones whose two wide stars are in our star table and pass every rule of the finder but the motion rule (G under 17, parallax over 25 errors, 2 to 30 thousand au, parallaxes agreeing), over the same share for the controls, at equal V and distance.
3. **f'** = of these, the share with RUWE under 1.4, at most 2 per cent double images, no second star within 2 thousand au by the census's rule, and no orbit solved by Gaia.
4. **KEEP' = S' f' / mean P**, P the model's chance as before. Errors as before.

**Checks.** K1': at least 40 controls, and 40 per cent of them pass step 2. K2': the test class (300 to 2,000 au) within 2.5 errors of 1; it is weak, one or two stars are expected. K3' as before. **K4', new:** a second way must agree within 2.5 errors: KEEP' from the census list itself, that is the first count divided by the model's chance to pass the motion rule (kick of the hidden star from `wbm20_hide.py`, wide orbit at the real separation by Newton) over the same chance for the controls.

**Known when this was written:** S' will be near 0.8 to 1 (126 of 302 against 38 of 75). f' is not known. If the model is right and nothing else is lost, f' = P = 0.19.

**What follows** is as on the frozen page: between A1's rows for 0.10, 0.25 and 0.40, in the logarithm; beyond them the nearest row, said to be a limit. A new row of the real pairs would be a new pass, and none is made.

**My guess:** KEEP' 0.8 +- 0.25, so beyond the rows and against the 0.25 used.
