# MVG1 frozen criteria: scorecard rows 35, 36 and 37 under CQ2 = MOVE (the swept state)

Frozen 2026-12-05, following the owner's "Yes, adopt MOVE"
(`closure_2026_12_05/OWNER_DECISION_2026-12-05b_CQ2_MOVE.md`). Committed alone, before any MVG1 script or number.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6, P9 and CQ2 = MOVE stay ADOPTED. Changes no scorecard word
by itself. No line here says the data confirm, support or rule out a theory.

## What is computed

RGD1's graded run ON (`closure_2026_11_29/RGD1_dwarf_rows_adopted_rule/rgd1_rb2.py --run ON`, RB2's code with the
adopted rule 6 layout) is copied unedited into this folder, with one change switched on by a new run name, MOVE:

- **The swept state.** Every hosted system's Jacobi cut r_J returned by `rJ_ad` is replaced by 1e-30 (in units of its
  Plummer a). The existing code then gives g = g_N + y m_adopt(r_J) / r^2. Since m_adopt is 0 as r_J goes to 0, that is
  g = g_N on the baryons alone: the hosted phantom is removed, as the decision states.
- **What it covers.** Every row the code grades through `rJ_ad`: the MW and M31 dwarf classes, the Coma UDGs, DF2,
  DF4, NGC 147, IC 1613 and Crater II.
- **What it leaves alone.** Systems the code treats as unhosted (rJ = inf) keep the law. Under MOVE they are at rest
  in their local clock.

The run OFF-switch must reproduce RGD1's committed ON output.

## Words (per row, per footing)

The words compare RB2's own labels in the MOVE run against RGD1's ON run: class labels (B CONSISTENT / B FAILS HIGH /
...) and the LOW rows' residuals.

- **UNCHANGED**, or **CHANGED: <ON label> -> <MOVE label>**, per class and footing.
- For the LOW rows (DF2, DF4, NGC 147, IC 1613, Cassiopeia III on alt), the graded quantity is the primary residual
  under MOVE, printed beside ON's. RB2's words "TIDES CANNOT / CAN REACH" describe the static B state. They are printed
  but marked NOT APPLICABLE under MOVE, where the hosted phantom is already gone.
- The lane word for each row is **ROW UNCHANGED** if no class label in that row changes on either footing, otherwise
  **ROW CHANGED** (with the list).

## Gates

- K1 (known answer): with the MOVE switch off, this folder's copy reproduces RGD1's committed `runs/rgd1_run_ON.json`
  class labels, lane label and LOW lists exactly, and the class medians to 1e-9.
- K2 (the swept field is Newton): gAd(R12, y, 1e-30, J) / g_N(R12, y) - 1 is below 1e-6 for y over 1e-4 to 10, with the
  central layout J of a 1e7 Msun dwarf, on both footings.
- K3 (RGD1's own known answers): KA_ok true in the MOVE run.

## Disclosure before the run

The recommendation and the decision named the Coma UDGs, the ultra-faints and row 36 as the rows that move. The lead
did not name the MW classical dwarfs (row 37, B CONSISTENT under ON) or the bright M31 dwarfs. Under a Newtonian
baryons-only prediction, the classical dwarfs are expected to move far from consistent. If MVG1 changes any row the
owner was not told about, that is reported to him first, and he is asked whether the adoption stands, as with rule 6 on
2026-11-29.

## What this does not do

It does not change the hosted rows' sweep model (XF1's swept state is taken as given), re-grade any row outside 35-37,
or edit RGD1.
