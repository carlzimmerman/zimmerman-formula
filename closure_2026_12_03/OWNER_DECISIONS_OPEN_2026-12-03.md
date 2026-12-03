# Open decisions for the owner, 2026-12-03 (one page)

These are listed for the owner and none is made here. Each one, when made, is a new dated decision file committed
alone, recorded as made after the rows were read. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9
stay ADOPTED.

## Where form B stands at the adopted P9 (after FBR1 and today's batch)

**9 PASSES, 6 FAILS, 1 NOT DECIDED.** The batch moved no gate word, and the name is not earned.
- **PASSES:** G1, G3, G4, G5, G6, G7, G9, G12, G14.
- **FAILS:**
  - **G0:** rules 5 and 6 cannot be built from the action. That holds at P9 too (`FBR1_form_b_rows_at_p9/G0B_AT_P9.md`),
    and 0 of 10 one-ingredient extensions clear the screen (`JSS1_joint_ingredient_screen/RESULT.md`).
  - **G2:** wide binaries, as frozen. It is Arm A's band.
  - **G8:** on the frozen light-cone criterion for H3.
  - **G10:** the low-surface-brightness discs.
  - **G11:** KiDS lensing beyond 0.5 Mpc.
  - **G13:** the outer cluster shear.
- **NOT DECIDED:** G15, because the DR4 wide-binary label is UNDECIDED.

## Decisions that are the owner's

1. **Which causality criterion grades H3 (G8c)?**
   - A, the light cone: the frozen reading, FAILS.
   - B, one global time: PASSES.
   - `FBR1_form_b_rows_at_p9/G8C_DECISION_MEMO.md`, first question.
2. **Should G8 grade the cold component's Jeans instability inside the Solar System at P9?**
   - Every wavelength above about 1,300 AU is unstable, with an e-fold of about 55 Myr. Only rule 6 keeps it out.
   - Under H2 as written, the answer is no: H2's first step is met at P9, and G8b turns only on the non-radial Pi^6
     test.
   - The same memo, second question.
3. **The G2 / G15 wording.**
   - Both gates are Arm A's by construction, so a screened form can never pass both.
   - A wording is proposed: G2 by the registered outcome map's own lines, under which form B reads PASSES (reworded
     after the data), and G15 by the action's own registered form.
   - `FBR1_form_b_rows_at_p9/WB_SECTOR_MEMO.md`, section 3.
4. **An erratum to scorecard rows 12 and 13 (PAPER72 v1.8).**
   - The adopted words (NO POWER, NO POWER) do not move.
   - The comparisons reported beside them do: once each region is counted once (FBR1 A4), row 12's late types in the
     primary design go from CONSISTENT to MISSES (data above) on both footings, and row 13's post hoc PASSES becomes
     FRAGILE on canonical too.
   - `FBR1_form_b_rows_at_p9/RESULT.md`, A4 section.
5. **Whether the red-team words enter the gate table.** None moves a parent gate.
   - G10b canonical: NOT DECIDED (RED TEAM), FRAGILE. It needs one shared sign of the SPARC inclination or distance
     errors.
   - G10d: NOT DECIDED (RED TEAM) on both footings, with the IMF across Kroupa to Salpeter.
   - G10c: stays FAILS.
   - G13a: stays FAILS in every reading; it needs 1.09-1.40 times the stated systematics.
   - `RTG10_red_team_g10_rows/RESULT.md`; `RTG13_red_team_cluster_shear/RESULT.md`.

## A correction to report, not a decision

The G11a numbers have changed twice today. Both changes follow from the rules as adopted, and the row FAILS throughout.
- First: neighbours were counted twice inside each lens's turnaround sphere (FBR1 A2).
- Second: they were counted around host-free lenses instead of B21's isolated ones (ISO1).
- The current reading: rule 6's layout falls short of KiDS by 0.18 dex at 0.5-1.1 Mpc and 0.27 dex at 1.3-2.7 Mpc, on
  both footings. The earlier "over-predicts beyond 1.3 Mpc" came from the host-free counts.
- The same two corrections apply to RGK1's rows 12 and 13 (item 4).
