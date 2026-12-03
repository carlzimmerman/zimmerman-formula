# FBR1 AMENDMENT A4: scorecard rows 12 and 13 re-graded with the audit's fix, as information

- Committed ALONE, before any script or number of this amendment.
- The lead session asked for it (2026-12-03), following A2's note that RGK1's re-grade of rows 12 and 13 used the
  convention the audit found counts cold charge twice.
- **Information only.** Nothing in the adopted scorecard or in PAPER72 v1.8 changes here. If a word moves, that is an
  erratum for the owner's dated decision.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## What can and cannot move (stated before any number)

- **The adopted scorecard words for rows 12 and 13 are NO POWER / NO POWER.** They rest on frozen known answers that
  failed:
  - Row 12: KO2's KA-3b. Its frozen label, NO VERDICT, "does not depend on any form-B layout" (RGK1 INVENTORY).
  - Row 13: ONE1's frozen kernel, KA-N.
  - The neighbour convention enters neither, so this re-grade cannot move either adopted word. That is checked by
    reading, not computed.
- **What can move is what RGK1 reported beside those words:**
  - Row 12: layout A's predicted outer-to-inner ratio R_pred, and its distance d = (R_data - R_pred) / s_tot, per type
    and design. RGK1's rule: |d| <= 2 reads LAYOUT CONSISTENT, else LAYOUT MISSES (data above / below)
    (`rgk1_ko2_grade.py` line 42).
  - Row 13: the post hoc A1 label ("KiDS host-free: PASSES / PASSES, fragile on alt") and its gate numbers.

## The one change (layout A_c, both footings)

- **Pairs.** Every lens-neighbour pair at projected separation d < r_ta(lens) gives the neighbour its baryons only.
- **r_ta(lens)** is the layout's own x_ta at the lens's catalogued M_gal and z (RGK1's interpolation corners for row
  12; the nearest node, as RGK1's v* census does, for row 13), times the lens's r_M on that footing.
- **Row 12 (KO2 chain, `rgk1_ko2B.py` copied):** for those pairs the layout table's weight is 0 and the centre point
  is the baryon-only point. A profile with no cold part has the point pi in the table's units; KA-X1 checks this to
  1e-12.
- **Row 13 (ONE1 chain, `rgk1_one1.py --a1` copied):** for those pairs the neighbour's kernel is the exact point-mass
  annulus kernel, 2 ln(r2 / max(r1, d)) for d < r2 and 0 beyond, with mass m_N rather than (1 + X) m_N. It applies to
  the graded A_c configuration only. ONE1's own known-answer configurations (ONE1_layout, Ec3_ownonly) are
  untouched.
- **Everything else as RGK1 committed it:** data, pool, shuffles, designs, fits, kernels, KA lines, A1's KO2 line for
  row 13. The KO2 cache is rebuilt by RGK1's `rgk1_ko2_rerun.py`, copied with its output names changed, into a
  scratch directory outside the repository.
- **Code.** Copies are made by a generator, `make_fbr1_r1213.py`, with asserted substitutions and committed diffs.
  Every read of RGK1's files goes to RGK1's folder; every write goes to this lane with an `fbr1_` name.

## Checks

- **Reproduction (must pass before any fixed number is used).** The copies with the fix off (`FBR1_EXCL=0`)
  reproduce RGK1's committed outputs:
  - Row 12: `rgk1_ko2B_A_c.json`'s predicted ratios, to 1e-9 relative.
  - Row 13: `rgk1_one1_A1.json`'s A_c gate z values and chi^2, to 1e-9 relative, and its label.
- **Null twin.** With the fix on but r_ta scaled to 0 (`FBR1_RTA_SCALE=0`), row 12 must reproduce the same committed
  numbers. This shows the patch acts only through the mask.
- **KA-X1:** the baryon-only centre point equals pi to 1e-12.
- **Second route:** r_ta for five lenses recomputed outside the chain from `rgk1_layout_eval` (the radius where the
  layout's cold mass reaches X). It must agree within the node spacing.

## Report

Per row, type and footing:
- the word under the fix next to RGK1's committed word;
- how far the number moved (R_pred and d for row 12; the gate z values, chi^2 and the label for row 13);
- the number of pairs inside r_ta.

## Compute

At most 5 processes at nice 17, in a scratch cache directory outside the repository.
