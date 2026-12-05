# GTL5 INDEX: every row of form B's gate table, per footing, and where it is certified in Lean

> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
> gravitating field component, never a particle. This index changes no gate word, relabels nothing and adopts
> nothing. A certificate checks the step from the quoted numbers to the word. It does not check the numbers,
> the physics, the data or the code that produced them.

Counts for form B by decision (the owner's G8 package, `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md`):
**10 PASSES / 5 FAILS / 1 NOT DECIDED** on each footing. G8 and G8c read PASSES by that decision; criterion A
(the light cone) reads FAILS for G8c and is printed beside it; criterion B was chosen after grading. The frozen
table (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`) reads 9 / 6 / 1.

Statuses, weakest first: NOT CERTIFIED < WAITS ON AN OWNER LINE < CITED < CERTIFIED UNDER STATED HYPOTHESES <
CERTIFIED. A gate line carries the weaker of its aggregation theorem and the sub-rows its word rests on.
`gtl5_index_check.py` checks every theorem and twin named here, compiles every file today, and checks the words
against TABLE.md and the decision (`gtl5_index_check.out`).

## Files (key: path, role)

| key | path | role |
|---|---|---|
| GTL1 | `closure_2026_12_04/GTL1_gate_table_in_lean/GateTable.lean` | certificate |
| GTL1M | `closure_2026_12_04/GTL1_gate_table_in_lean/GateTable_MUTATE.lean` | twins |
| GTL2 | `closure_2026_12_04/GTL2_uncertified_passing_gates/GTL2.lean` | certificate |
| GTL2M | `closure_2026_12_04/GTL2_uncertified_passing_gates/GTL2_MUTATE.lean` | twins |
| GTL3 | `closure_2026_12_04/GTL3_every_passing_row_in_lean/GTL3.lean` | certificate |
| GTL3M | `closure_2026_12_04/GTL3_every_passing_row_in_lean/GTL3_MUTATE.lean` | twins |
| GTL3P | `closure_2026_12_04/GTL3_every_passing_row_in_lean/GTL3_PROPOSED.lean` | PROPOSED (never a certificate) |
| GTL3PM | `closure_2026_12_04/GTL3_every_passing_row_in_lean/GTL3_PROPOSED_MUTATE.lean` | twins |
| GTL4 | `closure_2026_12_04/GTL4_every_failing_row_in_lean/GTL4.lean` | certificate |
| GTL4M | `closure_2026_12_04/GTL4_every_failing_row_in_lean/GTL4_MUTATE.lean` | twins |
| GTL4P | `closure_2026_12_04/GTL4_every_failing_row_in_lean/GTL4_PROPOSED.lean` | PROPOSED (never a certificate; no twin file) |
| GTL5 | `closure_2026_12_05/GTL5_remaining_lean_gaps/GTL5.lean` | certificate |
| GTL5M | `closure_2026_12_05/GTL5_remaining_lean_gaps/GTL5_MUTATE.lean` | twins |
| FBL1 | `closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.lean` | cited |
| FBL1M | `closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_MUTATE.lean` | twins |
| DR4RES1 | `closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean` | cited |
| DR4RES1M | `closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_MUTATE.lean` | twins |
| JCL1 | `closure_2026_11_28/JCL1_joint_closure_statement/JCL1.lean` | cited |
| JCL1M | `closure_2026_11_28/JCL1_joint_closure_statement/JCL1_MUTATE.lean` | twins |
| NOGO1 | `closure_2026_11_24/NOGO1_counted_once_halo_no_go/NOGO1.lean` | cited |
| NOGO1M | `closure_2026_11_24/NOGO1_counted_once_halo_no_go/NOGO1_MUTATE.lean` | twins |
| SV2C | `fable_independent_2026/lean_2026/SV2_causality.lean` | cited |
| SV2CM | `fable_independent_2026/lean_2026/SV2_causality_MUTATE.lean` | twins |
| SV2R | `fable_independent_2026/lean_2026/SV2_repair.lean` | cited |
| SV2RM | `fable_independent_2026/lean_2026/SV2_repair_MUTATE.lean` | twins |
| H2N5 | `closure_2026_12_04/H2N5_g8b_chain_certificate/H2N5.lean` | cited (G8b; counts only on an owner line) |
| H2N5M1 | `closure_2026_12_04/H2N5_g8b_chain_certificate/H2N5_MUTATE_M1.lean` | twins |
| H2N5M2 | `closure_2026_12_04/H2N5_g8b_chain_certificate/H2N5_MUTATE_M2.lean` | twins |
| H2N5M3 | `closure_2026_12_04/H2N5_g8b_chain_certificate/H2N5_MUTATE_M3.lean` | twins |

## The index

| row | footing | table word | word by decision | status | theorems | twins | note |
|---|---|---|---|---|---|---|---|
| G0 | canonical | FAILS | - | CITED | `GTL1:G0_canonical_word` | `GTL1M:TWIN_G0_canonical_word` | aggregation certified (GTL1); the word rests on G0b, which is CITED |
| G0a | canonical | PASSES | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL3:G0a_phi_momentum`, `GTL3:G0a_psi_momentum`, `GTL3:G0a_P_equation`, `GTL3:G0a_gauss`, `GTL3:G0a_law`, `GTL3:G0a_static_limit` | `GTL3M:TWIN_G0a_static_limit`, `GTL3M:TWIN_G0a_law` | hypotheses H-sympy, H-weak, H-screen, H-vac (mu_K = 0, not P9), H-flux, H-slip (GTL3 LEDGER); GTL3 asks the owner whether this limit is the meaning of 'derived' (a question, no PROPOSED line) |
| G0b | canonical | FAILS | - | CITED | `NOGO1:no_go`, `JCL1:J1_four_exits`, `JCL1:J6_one_exit_is_not_enough`, `GTL4:G0b_glue`, `GTL4:G0b_delivery` | `NOGO1M:no_go`, `JCL1M:J1_four_exits`, `JCL1M:J6_one_exit_is_not_enough`, `GTL4M:TWIN_G0b_glue`, `GTL4M:TWIN_G0b_delivery` | logic cited (NOGO1's H1-H12 are lane results; 'rule 6 derived => a route' is JCL1's member sense, not a theorem). Beside, not the table's word: FBR1 A3 at P9 reads neither word literally (GTL4 MISMATCH, reading-dependent): WAITS ON GTL4's P1 and P2 (GTL4P:P1_G0b_A3, GTL4P:P2_G0b_check) |
| G1 | canonical | PASSES | - | CERTIFIED | `GTL1:G1_canonical` | `GTL1M:TWIN_G1_canonical` | GTL1 |
| G2 | canonical | FAILS | - | CERTIFIED | `GTL1:G2_canonical` | `GTL1M:TWIN_G2_canonical` | GTL1 |
| G3 | canonical | PASSES | - | CERTIFIED | `GTL1:G3_canonical` | `GTL1M:TWIN_G3_canonical` | GTL1 |
| G4 | canonical | PASSES | - | CERTIFIED | `GTL1:G4_canonical` | `GTL1M:TWIN_G4_canonical` | GTL1 |
| G5 | canonical | PASSES | - | CERTIFIED | `GTL2:G5_psi_momentum`, `GTL2:G5_phi_momentum`, `GTL2:G5_P_momenta`, `GTL2:G5_slip_zero`, `GTL2:G5_source_needed`, `GTL2:G5_hedgehog`, `GTL2:G5_slip_canonical` | `GTL2M:TWIN_G5_slip_zero`, `GTL2M:TWIN_G5_slip_canonical` | at the record's scope (GTL2's H1-H3: static, spherical, O(GM), vacuum). Sub-claim not certified: the mass ratio 6.5e-5 has no frozen line, WAITS ON GTL3's P5r (GTL3P:G5r_under_P5r_canonical); GTL3 counted G5 without it |
| G6 | canonical | PASSES | - | CERTIFIED | `GTL1:G6_canonical` | `GTL1M:TWIN_G6_canonical` | GTL1; a pass by construction |
| G7 | canonical | PASSES | - | WAITS ON AN OWNER LINE | `GTL3P:G7_under_P7` | `GTL3PM:TWIN_G7_under_P7` | no frozen line: GTL3's P7 (the field list) is PROPOSED, not adopted; the PROPOSED theorem is not a certificate |
| G8 | canonical | FAILS | PASSES; G8c criterion A (light cone) FAILS beside it; criterion B chosen after grading | WAITS ON AN OWNER LINE | `GTL3:G8_word`, `GTL3:revised_words_canonical`, `GTL3:count_revised_canonical`, `GTL3:revised_carries_both`, `GTL3:dropping_A_is_another_table`, `GTL1:G8_canonical_word` | `GTL3M:TWIN_G8_word`, `GTL3M:TWIN_revised_carries_both`, `GTL1M:TWIN_G8_canonical_word` | aggregation certified (GTL3; GTL1's G8_canonical_word certifies the frozen FAILS, superseded by the decision); the word rests on G8b, which WAITS ON whether H2N5's discretised certificate counts |
| G8a | canonical | PASSES | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL3:G8a_KQ_second`, `GTL3:G8a_kin_entries`, `GTL3:G8a_sigma_eliminated`, `GTL3:G8a_tensor_minkowski` | `GTL3M:TWIN_G8a_kin_entries`, `GTL3M:TWIN_G8a_sigma_eliminated` | FRW and Minkowski tensor sector; Minkowski scalar sector and other backgrounds not in Lean (GTL3) |
| G8b | canonical | NOT DECIDED | PASSES, with limits L1-L5 | WAITS ON AN OWNER LINE | `H2N5:C1_chain`, `H2N5:C2_chain_from_Y`, `H2N5:Cont_inverse_step`, `H2N5:Cont_chain`, `H2N5:Td_assembly` | `H2N5M1:C1_chain`, `H2N5M2:C1_chain`, `H2N5M3:Cont_inverse_step` | H2N5: CHAIN CERTIFIED (DISCRETISED), CODE LINK CHECKED (numerically, not in Lean); continuum step under hypotheses H-W, H-R, H-T. Owner line: whether this discretised certificate counts. GTL3 listed three routes ('one of these is needed'); H2N5 meets its items 2 and 3, not item 1 |
| G8c | canonical | FAILS | PASSES by criterion B; criterion A (light cone) FAILS beside it; criterion B chosen after grading | CITED | `SV2C:tau_advances`, `SV2C:chain_advances`, `SV2C:luminal_return`, `GTL3:revised_carries_both`, `GTL4:G8cA_canonical`, `GTL4:G8cA_label`, `GTL4:G8c_aniso_canonical` | `SV2CM:tau_advances_spacelike`, `SV2CM:chain_any_sign`, `SV2CM:luminal_return_zero`, `GTL4M:TWIN_G8cA_canonical`, `GTL4M:TWIN_G8c_aniso_canonical` | criterion B CITED (SV2: Lean does not state that form B's signals meet its hypotheses); criterion A's FAILS CERTIFIED UNDER STATED HYPOTHESES (GTL4: AC18's v3s system at mu_K = 0 stands for form B at P9) |
| G9 | canonical | PASSES | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL1:G9_canonical`, `GTL2:G9_alpha1_canonical` | `GTL1M:TWIN_G9_canonical`, `GTL2M:TWIN_G9_alpha1_canonical` | alpha-hat1 = alpha1, beta = 0 from A22 / C8, Shao & Wex provenance: not tested (GTL3 LEDGER) |
| G10 | canonical | FAILS | - | CERTIFIED | `GTL1:G10_canonical_word` | `GTL1M:TWIN_G10_canonical_word` | aggregation; rests on G10d (CERTIFIED) and G10b (CERTIFIED) |
| G10a | canonical | PASSES | - | CERTIFIED | `GTL1:G10a_canonical` | `GTL1M:TWIN_G10a_canonical` | GTL1 |
| G10b | canonical | FAILS | - | CERTIFIED | `GTL1:G10b_canonical` | `GTL1M:TWIN_G10b_canonical` | GTL1 |
| G10c | canonical | FAILS | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G10c_AGC_canonical`, `GTL4:G10c_Malin_canonical`, `GTL4:G10c_Malin_SV4_canonical`, `GTL4:G10c_HUD_canonical`, `GTL5:G10c_HUD_word_canonical`, `GTL5:G10c_HUD_table_number` | `GTL4M:TWIN_G10c_AGC_canonical`, `GTL4M:TWIN_G10c_Malin_canonical`, `GTL5M:TWIN_G10c_HUD_word_canonical` | the word rests on AGC 114905 (Newtonian reading of the field) and Malin 1. HUD sub-claim: HIW1's frozen word NO VERDICT CERTIFIED (GTL5); the HUD medians (-0.65 canonical, -0.686 alt) as deciding numbers: NOT CERTIFIED, no frozen line maps them to FAIL |
| G10d | canonical | FAILS | - | CERTIFIED | `GTL1:G10d_canonical` | `GTL1M:TWIN_G10d_canonical` | GTL1; a line fail, not a significant one |
| G11 | canonical | FAILS | - | CERTIFIED | `GTL1:G11_canonical_word` | `GTL1M:TWIN_G11_canonical_word` | aggregation; rests on G11a (CERTIFIED) |
| G11a | canonical | FAILS | - | CERTIFIED | `FBL1:fbr1_every_stage_beyond_line_c`, `GTL1:G11a_canonical_outer_group` | `FBL1M:fbr1_every_stage_beyond_line_c`, `GTL1M:TWIN_G11a_canonical_outer_group` | GTL1 with FBL1 cited |
| G11b | canonical | NOT DECIDED | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G11b_row12_KA3b`, `GTL4:G11b_word`, `GTL4:G11b_row13_KAN_canonical`, `GTL5:G11b_row13_label_canonical` | `GTL4M:TWIN_G11b_row12_KA3b`, `GTL4M:TWIN_G11b_word`, `GTL5M:TWIN_G11b_row13_label_canonical` | NO VERDICT -> NO POWER is the owner's placement of 2026-11-29 (a decision, not arithmetic) |
| G11c | canonical | PASSES | - | CERTIFIED | `GTL1:G11c_canonical` | `GTL1M:TWIN_G11c_canonical` | GTL1; weak power |
| G12 | canonical | PASSES | - | CERTIFIED | `DR4RES1:lfl1_vector_canonical`, `DR4RES1:mwb1_vector_canonical`, `GTL1:G12_canonical_rule` | `DR4RES1M:lfl1_vector_canonical`, `GTL1M:TWIN_G12_canonical_rule` | GTL1 by citation + rule; a pass by the letter, without power |
| G13 | canonical | FAILS | - | CERTIFIED | `GTL1:G13_canonical_word` | `GTL1M:TWIN_G13_canonical_word` | aggregation; rests on G13a (CERTIFIED) |
| G13a | canonical | FAILS | - | CERTIFIED | `GTL1:G13a_canonical` | `GTL1M:TWIN_G13a_canonical` | GTL1 |
| G13b | canonical | NOT DECIDED | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G13b_lines`, `GTL4:G13b_word` | `GTL4M:TWIN_G13b_lines`, `GTL4M:TWIN_G13b_word` | row 15's hydrostatic mass (untested) |
| G13c | canonical | NOT DECIDED | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G13c_brackets`, `GTL4:G13c_word` | `GTL4M:TWIN_G13c_brackets`, `GTL4M:TWIN_G13c_word` | the stripped gas, measured by nothing |
| G13d | canonical | NOT DECIDED | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G13d_row18`, `GTL4:G13d_word` | `GTL4M:TWIN_G13d_row18`, `GTL4M:TWIN_G13d_word` | row 17's NO POWER quotes no line; NOT EVALUABLE -> NO POWER is a placement |
| G14 | canonical | PASSES | - | WAITS ON AN OWNER LINE | `GTL3P:G14_under_P14a`, `GTL3P:G14_under_P14b_canonical`, `GTL2:G14_shared_H0free`, `GTL2:G14_tied_canonical` | `GTL3PM:TWIN_G14_under_P14a`, `GTL3PM:TWIN_G14_under_P14b_canonical` | PASSES BY CONSTRUCTION, no frozen line: P14a reads PASSES, P14b reads not PASSES (the owner's choice decides the word); GTL2's theorems are partial |
| G15 | canonical | NOT DECIDED | - | CERTIFIED | `DR4RES1:wb_label_canonical`, `DR4RES1:wb_R_label` | `DR4RES1M:wb_label_canonical`, `DR4RES1M:wb_R_label` | GTL1 by citation; label UNDECIDED |
| R25 | canonical | FAILS | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:R25_canonical_KL1`, `GTL4:R25_canonical_P4` | `GTL4M:TWIN_R25_canonical_KL1`, `GTL4M:TWIN_R25_canonical_P4` | KL1's word counts because its twin TW-L bites (quoted); the exact junction |
| R21 | canonical | PASSES | - | CERTIFIED | `GTL3:R21_canonical` | `GTL3M:TWIN_R21_canonical` | GTL3; the older gate |
| R36 | canonical | FAILS | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:R36_canonical`, `GTL5:R36_row_canonical`, `GTL5:R36_NGC147_canonical`, `GTL5:R36_IC1613_canonical`, `GTL5:R36_NGC147_canonical_s_formula`, `GTL5:R36_IC1613_canonical_s_formula` | `GTL4M:TWIN_R36_canonical`, `GTL5M:TWIN_R36_row_canonical`, `GTL5M:TWIN_R36_NGC147_canonical`, `GTL5M:TWIN_R36_IC1613_canonical` | all four objects now certified (NGC 147 and IC 1613 by GTL5 from rb2.json); the shared estimator, M/L 2 and no gas term are untested |
| RKZ | canonical | FAILS | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:RKZ_canonical` | `GTL4M:TWIN_RKZ_canonical` | P4's v3 AQUAL disc stands for form B's Milky Way rows (carried) |
| G0 | alt | FAILS | - | CITED | `GTL1:G0_alt_word` | `GTL1M:TWIN_G0_alt_word` | aggregation certified (GTL1); the word rests on G0b, which is CITED |
| G0a | alt | PASSES | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL3:G0a_phi_momentum`, `GTL3:G0a_psi_momentum`, `GTL3:G0a_P_equation`, `GTL3:G0a_gauss`, `GTL3:G0a_law`, `GTL3:G0a_static_limit` | `GTL3M:TWIN_G0a_static_limit`, `GTL3M:TWIN_G0a_law` | hypotheses H-sympy, H-weak, H-screen, H-vac (mu_K = 0, not P9), H-flux, H-slip (GTL3 LEDGER); GTL3 asks the owner whether this limit is the meaning of 'derived' (a question, no PROPOSED line) |
| G0b | alt | FAILS | - | CITED | `NOGO1:no_go`, `JCL1:J1_four_exits`, `JCL1:J6_one_exit_is_not_enough`, `GTL4:G0b_glue`, `GTL4:G0b_delivery` | `NOGO1M:no_go`, `JCL1M:J1_four_exits`, `JCL1M:J6_one_exit_is_not_enough`, `GTL4M:TWIN_G0b_glue`, `GTL4M:TWIN_G0b_delivery` | logic cited (NOGO1's H1-H12 are lane results; 'rule 6 derived => a route' is JCL1's member sense, not a theorem). Beside, not the table's word: FBR1 A3 at P9 reads neither word literally (GTL4 MISMATCH, reading-dependent): WAITS ON GTL4's P1 and P2 (GTL4P:P1_G0b_A3, GTL4P:P2_G0b_check) |
| G1 | alt | PASSES | - | CERTIFIED | `GTL1:G1_alt` | `GTL1M:TWIN_G1_alt` | GTL1 |
| G2 | alt | FAILS | - | CERTIFIED | `GTL1:G2_alt` | `GTL1M:TWIN_G2_alt` | GTL1 |
| G3 | alt | PASSES | - | CERTIFIED | `GTL1:G3_alt` | `GTL1M:TWIN_G3_alt` | GTL1 |
| G4 | alt | PASSES | - | CERTIFIED | `GTL1:G4_alt` | `GTL1M:TWIN_G4_alt` | GTL1 |
| G5 | alt | PASSES | - | CERTIFIED | `GTL2:G5_psi_momentum`, `GTL2:G5_phi_momentum`, `GTL2:G5_P_momenta`, `GTL2:G5_slip_zero`, `GTL2:G5_source_needed`, `GTL2:G5_hedgehog`, `GTL2:G5_slip_alt` | `GTL2M:TWIN_G5_slip_zero`, `GTL2M:TWIN_G5_slip_alt` | at the record's scope (GTL2's H1-H3: static, spherical, O(GM), vacuum). Sub-claim not certified: the mass ratio 6.5e-5 has no frozen line, WAITS ON GTL3's P5r (GTL3P:G5r_under_P5r_alt); GTL3 counted G5 without it |
| G6 | alt | PASSES | - | CERTIFIED | `GTL1:G6_alt` | `GTL1M:TWIN_G6_alt` | GTL1; a pass by construction |
| G7 | alt | PASSES | - | WAITS ON AN OWNER LINE | `GTL3P:G7_under_P7` | `GTL3PM:TWIN_G7_under_P7` | no frozen line: GTL3's P7 (the field list) is PROPOSED, not adopted; the PROPOSED theorem is not a certificate |
| G8 | alt | FAILS | PASSES; G8c criterion A (light cone) FAILS beside it; criterion B chosen after grading | WAITS ON AN OWNER LINE | `GTL3:G8_word`, `GTL3:revised_words_alt`, `GTL3:count_revised_alt`, `GTL3:revised_carries_both`, `GTL3:dropping_A_is_another_table`, `GTL1:G8_alt_word` | `GTL3M:TWIN_G8_word`, `GTL3M:TWIN_revised_carries_both`, `GTL1M:TWIN_G8_alt_word` | aggregation certified (GTL3; GTL1's G8_alt_word certifies the frozen FAILS, superseded by the decision); the word rests on G8b, which WAITS ON whether H2N5's discretised certificate counts |
| G8a | alt | PASSES | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL3:G8a_KQ_second`, `GTL3:G8a_kin_entries`, `GTL3:G8a_sigma_eliminated`, `GTL3:G8a_tensor_minkowski` | `GTL3M:TWIN_G8a_kin_entries`, `GTL3M:TWIN_G8a_sigma_eliminated` | FRW and Minkowski tensor sector; Minkowski scalar sector and other backgrounds not in Lean (GTL3) |
| G8b | alt | NOT DECIDED | PASSES, with limits L1-L5 | WAITS ON AN OWNER LINE | `H2N5:C1_chain`, `H2N5:C2_chain_from_Y`, `H2N5:Cont_inverse_step`, `H2N5:Cont_chain`, `H2N5:Td_assembly` | `H2N5M1:C1_chain`, `H2N5M2:C1_chain`, `H2N5M3:Cont_inverse_step` | H2N5: CHAIN CERTIFIED (DISCRETISED), CODE LINK CHECKED (numerically, not in Lean); continuum step under hypotheses H-W, H-R, H-T. Owner line: whether this discretised certificate counts. GTL3 listed three routes ('one of these is needed'); H2N5 meets its items 2 and 3, not item 1 |
| G8c | alt | FAILS | PASSES by criterion B; criterion A (light cone) FAILS beside it; criterion B chosen after grading | CITED | `SV2C:tau_advances`, `SV2C:chain_advances`, `SV2C:luminal_return`, `GTL3:revised_carries_both`, `GTL4:G8cA_alt`, `GTL4:G8cA_label`, `GTL4:G8c_aniso_alt` | `SV2CM:tau_advances_spacelike`, `SV2CM:chain_any_sign`, `SV2CM:luminal_return_zero`, `GTL4M:TWIN_G8cA_alt`, `GTL4M:TWIN_G8c_aniso_alt` | criterion B CITED (SV2: Lean does not state that form B's signals meet its hypotheses); criterion A's FAILS CERTIFIED UNDER STATED HYPOTHESES (GTL4: AC18's v3s system at mu_K = 0 stands for form B at P9) |
| G9 | alt | PASSES | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL1:G9_alt`, `GTL2:G9_alpha1_alt` | `GTL1M:TWIN_G9_alt`, `GTL2M:TWIN_G9_alpha1_alt` | alpha-hat1 = alpha1, beta = 0 from A22 / C8, Shao & Wex provenance: not tested (GTL3 LEDGER) |
| G10 | alt | FAILS | - | CERTIFIED | `GTL1:G10_alt_word` | `GTL1M:TWIN_G10_alt_word` | aggregation; rests on G10d (CERTIFIED) |
| G10a | alt | PASSES | - | CERTIFIED | `GTL1:G10a_alt` | `GTL1M:TWIN_G10a_alt` | GTL1 |
| G10b | alt | PASSES | - | CERTIFIED | `GTL1:G10b_alt` | `GTL1M:TWIN_G10b_alt` | GTL1 |
| G10c | alt | FAILS | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G10c_AGC_alt`, `GTL4:G10c_Malin_alt`, `GTL4:G10c_Malin_SV4_alt`, `GTL4:G10c_HUD_alt`, `GTL5:G10c_HUD_word_alt`, `GTL5:G10c_HUD_table_number` | `GTL4M:TWIN_G10c_AGC_alt`, `GTL4M:TWIN_G10c_Malin_alt`, `GTL5M:TWIN_G10c_HUD_word_alt` | the word rests on AGC 114905 (Newtonian reading of the field) and Malin 1. HUD sub-claim: HIW1's frozen word NO VERDICT CERTIFIED (GTL5); the HUD medians (-0.65 canonical, -0.686 alt) as deciding numbers: NOT CERTIFIED, no frozen line maps them to FAIL |
| G10d | alt | FAILS | - | CERTIFIED | `GTL1:G10d_alt` | `GTL1M:TWIN_G10d_alt` | GTL1; a line fail, not a significant one |
| G11 | alt | FAILS | - | CERTIFIED | `GTL1:G11_alt_word` | `GTL1M:TWIN_G11_alt_word` | aggregation; rests on G11a (CERTIFIED) |
| G11a | alt | FAILS | - | CERTIFIED | `FBL1:fbr1_every_stage_beyond_line_a`, `GTL1:G11a_alt_outer_group` | `FBL1M:fbr1_every_stage_beyond_line_a`, `GTL1M:TWIN_G11a_alt_outer_group` | GTL1 with FBL1 cited |
| G11b | alt | NOT DECIDED | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G11b_row12_KA3b`, `GTL4:G11b_word`, `GTL5:G11b_row13_label_alt` | `GTL4M:TWIN_G11b_row12_KA3b`, `GTL4M:TWIN_G11b_word`, `GTL5M:TWIN_G11b_row13_label_alt` | NO VERDICT -> NO POWER is the owner's placement of 2026-11-29 (a decision, not arithmetic); row 13 on alt: RGK1's frozen run completed by GTL5 (rgk1_one1.py resumed unchanged) |
| G11c | alt | PASSES | - | CERTIFIED | `GTL1:G11c_alt` | `GTL1M:TWIN_G11c_alt` | GTL1; weak power |
| G12 | alt | PASSES | - | CERTIFIED | `DR4RES1:lfl1_vector_alt`, `DR4RES1:mwb1_vector_alt`, `GTL1:G12_alt_rule` | `DR4RES1M:lfl1_vector_alt`, `GTL1M:TWIN_G12_alt_rule` | GTL1 by citation + rule; a pass by the letter, without power |
| G13 | alt | FAILS | - | CERTIFIED | `GTL1:G13_alt_word` | `GTL1M:TWIN_G13_alt_word` | aggregation; rests on G13a (CERTIFIED) |
| G13a | alt | FAILS | - | CERTIFIED | `GTL1:G13a_alt` | `GTL1M:TWIN_G13a_alt` | GTL1 |
| G13b | alt | NOT DECIDED | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G13b_lines`, `GTL4:G13b_word` | `GTL4M:TWIN_G13b_lines`, `GTL4M:TWIN_G13b_word` | row 15's hydrostatic mass (untested) |
| G13c | alt | NOT DECIDED | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G13c_brackets`, `GTL4:G13c_word` | `GTL4M:TWIN_G13c_brackets`, `GTL4M:TWIN_G13c_word` | the stripped gas, measured by nothing |
| G13d | alt | NOT DECIDED | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:G13d_row18`, `GTL4:G13d_word` | `GTL4M:TWIN_G13d_row18`, `GTL4M:TWIN_G13d_word` | row 17's NO POWER quotes no line; NOT EVALUABLE -> NO POWER is a placement |
| G14 | alt | PASSES | - | WAITS ON AN OWNER LINE | `GTL3P:G14_under_P14a`, `GTL3P:G14_under_P14b_alt`, `GTL2:G14_shared_H0free`, `GTL2:G14_tied_alt` | `GTL3PM:TWIN_G14_under_P14a`, `GTL3PM:TWIN_G14_under_P14b_alt` | PASSES BY CONSTRUCTION, no frozen line: P14a reads PASSES, P14b reads not PASSES (the owner's choice decides the word); GTL2's theorems are partial |
| G15 | alt | NOT DECIDED | - | CERTIFIED | `DR4RES1:wb_label_alt`, `DR4RES1:wb_R_label` | `DR4RES1M:wb_label_alt`, `DR4RES1M:wb_R_label` | GTL1 by citation; label UNDECIDED |
| R25 | alt | FAILS | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:R25_alt_KL1`, `GTL4:R25_alt_P4` | `GTL4M:TWIN_R25_alt_KL1`, `GTL4M:TWIN_R25_alt_P4` | KL1's word counts because its twin TW-L bites (quoted); the exact junction |
| R21 | alt | FAILS | - | CERTIFIED | `GTL4:R21_alt` | `GTL4M:TWIN_R21_alt` | GTL4; the older gate |
| R36 | alt | FAILS | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:R36_alt`, `GTL5:R36_row_alt`, `GTL5:R36_NGC147_alt`, `GTL5:R36_IC1613_alt`, `GTL5:R36_NGC147_alt_s_formula`, `GTL5:R36_IC1613_alt_s_formula` | `GTL4M:TWIN_R36_alt`, `GTL5M:TWIN_R36_row_alt`, `GTL5M:TWIN_R36_NGC147_alt`, `GTL5M:TWIN_R36_IC1613_alt` | all four objects now certified (NGC 147 and IC 1613 by GTL5 from rb2.json); the shared estimator, M/L 2 and no gas term are untested |
| RKZ | alt | FAILS | - | CERTIFIED UNDER STATED HYPOTHESES | `GTL4:RKZ_alt` | `GTL4M:TWIN_RKZ_alt` | P4's v3 AQUAL disc stands for form B's Milky Way rows (carried) |

## Counts by status (per footing; printed by the check, never pooled)

See `gtl5_index_check.out`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
