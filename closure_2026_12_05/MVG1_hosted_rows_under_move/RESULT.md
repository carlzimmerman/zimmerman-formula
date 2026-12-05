# MVG1 result: under CQ2 = MOVE the swept hosted dwarfs read as Newton on their stars, and rows 37 and 35 fail by over a dex

Criteria `FROZEN_CRITERIA.md` (committed alone, local dbfc4dfeb9). Code: RGD1's `rgd1_rb2.py` copied unedited as
`mvg1_rb2.py`, plus the MOVE switch in `mvg1_rb2.diff` (rJ_ad -> 1e-30). Grader `mvg1_grade.py`. kappa = 1/2 and 5.41
FITTED. Footings never pooled. Changes no scorecard word by itself. No line here says the data confirm, support or rule
out a theory.

## Gates: K1, K2, K3 PASS

- K1: this folder's ON run reproduces RGD1's committed ON output exactly (labels, LOW lists, medians to 0.0).
- K2: the swept field equals g_N to 0.0.
- K3: RGD1's own known answers hold in the MOVE run.

## Words

| row | word | what moves (primary residual, dex; canonical / alt) |
|---|---|---|
| 35, MW ultra-faints and bright M31 dwarfs | **ROW UNCHANGED** (still B FAILS HIGH) | ultra-faints +0.63 -> **+2.15** / +0.59 -> +2.15; bright M31 +0.27 -> **+1.56** / +0.23 -> +1.56 |
| 36, DF2, DF4, NGC 147, IC 1613 | **ROW CHANGED**: LOW list {NGC 147, IC 1613, DF2, DF4} (+ Cassiopeia III alt) -> {IC 1613} | DF2 -1.71 -> **+0.30** +- 0.73; DF4 -2.17 -> **-0.24** +- 0.79 (predicted sigma 20 -> 7.3 and 18.7 -> 7.1 km/s); NGC 147 -0.56 -> -0.17; IC 1613 unchanged (-0.54 / -0.58, isolated, keeps the law); Cassiopeia III (alt) -0.23 -> +0.88 |
| 37, Coma UDGs and MW classical dwarfs | **ROW CHANGED**: B CONSISTENT -> **B FAILS HIGH** for both classes, both footings | Coma UDGs +0.33 -> **+1.41** / +0.29 -> +1.41; MW classical +0.28 -> **+1.21** / +0.24 -> +1.21 |

Lane label: B FAILS ON THE HOSTED ROWS. The classes failing on both footings go from 2 (MW ultra-faint, bright M31) to
4 (+ Coma UDGs, MW classical).

## What it means

Swept means Newton on the stars alone. That is what every hosted dwarf becomes under MOVE.
- **Row 36 gets better.** The galaxies observed with little or no excess dispersion now match:
  - DF2 and DF4 are consistent with their Newtonian predictions within their errors;
  - NGC 147 moves most of the way to Newton.
- **Rows 37 and 35 get much worse.** The galaxies observed with a large excess (classical dwarf spheroidals,
  ultra-faints, Coma UDGs) now sit 1.2 to 2.2 dex above the form, the size of the classic baryons-only shortfall.
- **IC 1613 keeps the law,** because the code treats it as unhosted (isolated), as MOVE prescribes.

## Disclosure

The recommendation (CQ2R1) and the decision named the Coma UDGs, the ultra-faints and row 36. They did not name the MW
classical dwarfs (B CONSISTENT -> B FAILS HIGH by +1.2 dex) or the bright M31 dwarfs (+1.56 dex). The size of the moves
(more than a dex) was not stated either.

As the criteria require, this is reported to the owner first, and he is asked whether the adoption stands. The
decision, the criteria and this result are committed locally and held from origin until he answers.

## Files

`FROZEN_CRITERIA.md`, `mvg1_rb2.py`, `mvg1_rb2.diff`, `runs/mvg1_run_ON.*`, `runs/mvg1_run_MOVE.*`, `mvg1_grade.py`,
`mvg1.out` / `.json`.

## Note 2026-12-05, after the owner's answer

The owner withdrew CQ2 = MOVE for now (`closure_2026_12_05/OWNER_DECISION_2026-12-05c_CQ2_MOVE_WITHDRAWN.md`). MVG1 is
pushed as information only: no row word changes, and the hosted rows keep their static grading. The rows above say what
MOVE would cost if it returns.
