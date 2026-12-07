# G16: the row added to form B's gate table by the owner's decision of 2026-12-07 (decision 12-07l)

> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. A halo is a comparison
> model only. This file computes nothing new and adopts nothing. **G16 was made a gate after it had been graded:**
> PSR1's criteria were frozen before the data were opened, but G16 is not one of the sixteen gates frozen on
> 2026-12-03. The frozen table (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`) and the
> Lean index (`closure_2026_12_05/GTL5_remaining_lean_gaps/GTL5_INDEX.md`) are not edited.

Every `path:line` below carries a verbatim excerpt of the cited line. `g16_row_check.py` re-reads each one from the
working tree (`g16_row_check.out`; the planted-error twin is `g16_row_check_TWIN.out`). The Lean file `G16.lean`
certifies the step from the quoted numbers to the word and the counts; it does not check the numbers, the physics,
the data or the code that produced them.

## The row (columns as in the frozen table)

| id | gate (what PASSES needs) | footing | word | deciding number | source: `path:line` "excerpt" | what would change this word |
|---|---|---|---|---|---|---|
| **G16** | the Milky Way's off-plane field: published pulsar line-of-sight accelerations against the law's exact field and the like-for-like predicted halo on the same halo-free baryons: `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/PSR1_CRITERIA.md:54` "**HALO PREFERRED** if D <= -4 on every one" | canonical | **FAILS** | D = chi2_halo - chi2_law from -100.28 to -64.97 over four census rows and four halo masses (line -4); evaluability S 3.179 (line 2) | `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_grade_real.out:14` "min -100.28, max -64.97 -> **HALO PREFERRED**"; `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_gate.out:86` "canonical EVALUABLE (smallest S 3.179)"; `closure_2026_12_07/OWNER_DECISION_2026-12-07l_PULSAR_VERTICAL_FIELD_ROW.md:26` "Yes, add it" | longer timing baselines; independent distances for J1909-3744 and J2145-0750; a re-grade with an outlier rule frozen beforehand |
| **G16** | the same | alt | **FAILS** | D from -95.98 to -57.35; evaluability S 3.587 | `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_grade_real.out:29` "min -95.98, max -57.35 -> **HALO PREFERRED**"; `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/psr1_gate.out:86` "alt EVALUABLE (smallest S 3.587)" | the same |

## Printed beside the word, always (the decision's three conditions)

1. **NEITHER DESCRIBES THE DATA.** `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/RESULT.md:13`
   "**Every row also carries the frozen flag NEITHER DESCRIBES THE DATA.**" chi2 per pulsar is 31 to 41 for every
   model, the comparison halo included.
2. **The size is about 2 to 4 sigma, not D.**
   `closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations/RESULT.md:72` "about 2 to 4 sigma against the law's
   vertical pull, is the honest size". That number is a post-result reading (two pulsars that no model comes within
   5 sigma of removed, errors scaled by the scatter).
3. **Made a gate after grading**, as stated at the top.

## Counts by decision (both footings)

| | PASSES | FAILS | NOT DECIDED |
|---|---|---|---|
| the sixteen frozen gates, as frozen | 9 | 6 | 1 |
| the sixteen, by the G8 decision (light-cone FAILS printed beside G8) | 10 | 5 | 1 |
| **seventeen rows, with G16** | **10** | **6** | **1** |

PASSES G1, G3, G4, G5, G6, G7, G8, G9, G12, G14; FAILS G0, G2, G10, G11, G13, G16; NOT DECIDED G15.

## Reading rule for a re-grade: PROPOSED, not decided by the owner

If PSR1's frozen grade is ever re-run on new data: G16 reads FAILS on a footing iff the frozen word there is HALO
PREFERRED; NOT DECIDED if the footing is NOT EVALUABLE; PASSES otherwise (LAW PREFERRED or NOT DISTINGUISHED), in
the manner of G12's letter ("does not prefer the rival"). The owner has decided the present word only.

## Limits that travel with the row

One acceleration per pulsar from published tables; two compilations that share most of their timing data; the law
read as exact AQUAL off the plane (form B's static limit inside R_3); neither model matched to the measured rotation
speed on the halo-free rows; two blind-handling slips recorded before the grade. Full list: `RESULT.md`.

## Superseded in word (added 2026-12-07, after decision 12-07n)

The owner's decision 2026-12-07n changed G16's word to NOT DECIDED for form B, with the exact-field reading's FAILS
printed beside it, and the counts over seventeen rows to 10 / 5 / 2. The row as it now reads is in
G16_ROW_2026-12-07n.md, beside this file. Everything above is kept as it was written under decision 12-07l.
