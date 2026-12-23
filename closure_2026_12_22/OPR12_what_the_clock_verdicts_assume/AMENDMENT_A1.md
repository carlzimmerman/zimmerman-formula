# OPR12 amendment A1: the lone pairs scored again without the simulation's lost halos

2026-12-22, 23:16. Committed alone, before its numbers. **Not blind:** the reader of verdict 1 already has rough numbers (one mock sky, no second program): the score at stiffness 2 per Mpc goes from 5.5 / 5.7 to 4.8 / 5.0 or to 3.6 / 3.6, and the score at 0 stays above 6 in the main row. I expect every clock's pair score to fall.

## Why

Every pair score on record (MGP1, WGH1, KTP1, CLF5, OPR8, OPR9, KWH1, OPR11, FCP1) divides DESI's speeds by the speeds of the same pairs in one simulated sky, and moves that sky's pairs under each clock. In that sky some galaxies are "orphans": the simulation lost their halo, and their place and speed come from a recipe. By the reader's count they sit in about 34, 14, 5 and 3 per cent of the pairs from the inner ring outward, and near a host they move at about half the speed of other satellites (WFI15's table). None of those pages names them. Speeds nobody computed should not carry a verdict.

## What is done

Three simulated skies: **AS IS**; **FAST**, orphans moved at the speed of other satellites at the same place (WFI15's ratios), everything else kept; **OUT**, pairs with an orphan left out, in the ratio to DESI and among the pairs that are moved.
- The ratio DESI/simulation is made again for each sky with MGP1's own `sim`, `weights`, `widths`, 13 seeds; the replay again with `truepairs`.
- Scored with KWH1's `grade` unchanged, with this sky's ratio and this sky's replay without a clock. For OUT the model's light changes too, and with it the weight: the reader's factor is made again here.
- Clocks: one stiffness at 0, 2, 3.5 with all charge pushed; KWH1's own clock at its best settings on each footing; OPR11's threshold clock at y0 0.08, 0.10, 0.13.
- Checks: AS IS gives the scores on record to 0.1; the orphan shares agree with the reader's; no clock at all scores below 3 in every sky.

## What is read from it

For each clock: does its word change in FAST, in OUT, in both? Lines 3 and 5 as before.
- **RESTS ON THE LOST HALOS** if the word turns in both skies. **LEANS ON THEM** if in one. **DOES NOT** if in none.
- Which sky is nearer the truth is not decided here. OUT throws away close satellites that the real sky does contain, so it is too kind to a clock if the recipe's speeds are about right. AS IS is too hard if the recipe slows them too much.
- No verdict of another lane is changed by this. Their owners and the closing page's owner are told.

Termination line: OPR12 A1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
