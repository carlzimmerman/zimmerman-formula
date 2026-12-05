#!/usr/bin/env python3
"""GTL5: write GTL5_INDEX.md, one line per row of form B's gate table (and the four rows outside it) per footing.
The index is checked by gtl5_index_check.py, which parses the Markdown independently of this script.

A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
data or the code that produced them.

    python3 -I gtl5_index_build.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
D4 = "closure_2026_12_04/"
FILES = [  # key, path, role
    ("GTL1", D4 + "GTL1_gate_table_in_lean/GateTable.lean", "certificate"),
    ("GTL1M", D4 + "GTL1_gate_table_in_lean/GateTable_MUTATE.lean", "twins"),
    ("GTL2", D4 + "GTL2_uncertified_passing_gates/GTL2.lean", "certificate"),
    ("GTL2M", D4 + "GTL2_uncertified_passing_gates/GTL2_MUTATE.lean", "twins"),
    ("GTL3", D4 + "GTL3_every_passing_row_in_lean/GTL3.lean", "certificate"),
    ("GTL3M", D4 + "GTL3_every_passing_row_in_lean/GTL3_MUTATE.lean", "twins"),
    ("GTL3P", D4 + "GTL3_every_passing_row_in_lean/GTL3_PROPOSED.lean", "PROPOSED (never a certificate)"),
    ("GTL3PM", D4 + "GTL3_every_passing_row_in_lean/GTL3_PROPOSED_MUTATE.lean", "twins"),
    ("GTL4", D4 + "GTL4_every_failing_row_in_lean/GTL4.lean", "certificate"),
    ("GTL4M", D4 + "GTL4_every_failing_row_in_lean/GTL4_MUTATE.lean", "twins"),
    ("GTL4P", D4 + "GTL4_every_failing_row_in_lean/GTL4_PROPOSED.lean", "PROPOSED (never a certificate; no twin file)"),
    ("GTL5", "closure_2026_12_05/GTL5_remaining_lean_gaps/GTL5.lean", "certificate"),
    ("GTL5M", "closure_2026_12_05/GTL5_remaining_lean_gaps/GTL5_MUTATE.lean", "twins"),
    ("FBL1", "closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.lean", "cited"),
    ("FBL1M", "closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_MUTATE.lean", "twins"),
    ("DR4RES1", "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean", "cited"),
    ("DR4RES1M", "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_MUTATE.lean", "twins"),
    ("JCL1", "closure_2026_11_28/JCL1_joint_closure_statement/JCL1.lean", "cited"),
    ("JCL1M", "closure_2026_11_28/JCL1_joint_closure_statement/JCL1_MUTATE.lean", "twins"),
    ("NOGO1", "closure_2026_11_24/NOGO1_counted_once_halo_no_go/NOGO1.lean", "cited"),
    ("NOGO1M", "closure_2026_11_24/NOGO1_counted_once_halo_no_go/NOGO1_MUTATE.lean", "twins"),
    ("SV2C", "fable_independent_2026/lean_2026/SV2_causality.lean", "cited"),
    ("SV2CM", "fable_independent_2026/lean_2026/SV2_causality_MUTATE.lean", "twins"),
    ("SV2R", "fable_independent_2026/lean_2026/SV2_repair.lean", "cited"),
    ("SV2RM", "fable_independent_2026/lean_2026/SV2_repair_MUTATE.lean", "twins"),
    ("H2N5", D4 + "H2N5_g8b_chain_certificate/H2N5.lean", "cited (G8b; counts only on an owner line)"),
    ("H2N5M1", D4 + "H2N5_g8b_chain_certificate/H2N5_MUTATE_M1.lean", "twins"),
    ("H2N5M2", D4 + "H2N5_g8b_chain_certificate/H2N5_MUTATE_M2.lean", "twins"),
    ("H2N5M3", D4 + "H2N5_g8b_chain_certificate/H2N5_MUTATE_M3.lean", "twins"),
]

CERT, CUSH, CITED, WAITS, NOTC = ("CERTIFIED", "CERTIFIED UNDER STATED HYPOTHESES", "CITED",
                                  "WAITS ON AN OWNER LINE", "NOT CERTIFIED")
G8A = "criterion A (light cone) FAILS beside it; criterion B chosen after grading"


def S(ft):
    return "canonical" if ft == "c" else "alt"


def rows(ft):
    s = S(ft)
    g1 = lambda n: "GTL1:%s_%s" % (n, s)                     # noqa: E731
    g1t = lambda n: "GTL1M:TWIN_%s_%s" % (n, s)              # noqa: E731
    R = []
    # (row, table word, decision word, status, theorems, twins, note)
    R.append(("G0", "FAILS", "-", CITED, ["GTL1:G0_%s_word" % s], ["GTL1M:TWIN_G0_%s_word" % s],
              "aggregation certified (GTL1); the word rests on G0b, which is CITED"))
    R.append(("G0a", "PASSES", "-", CUSH,
              ["GTL3:G0a_phi_momentum", "GTL3:G0a_psi_momentum", "GTL3:G0a_P_equation", "GTL3:G0a_gauss",
               "GTL3:G0a_law", "GTL3:G0a_static_limit"],
              ["GTL3M:TWIN_G0a_static_limit", "GTL3M:TWIN_G0a_law"],
              "hypotheses H-sympy, H-weak, H-screen, H-vac (mu_K = 0, not P9), H-flux, H-slip (GTL3 LEDGER); GTL3 asks "
              "the owner whether this limit is the meaning of 'derived' (a question, no PROPOSED line)"))
    R.append(("G0b", "FAILS", "-", CITED,
              ["NOGO1:no_go", "JCL1:J1_four_exits", "JCL1:J6_one_exit_is_not_enough", "GTL4:G0b_glue",
               "GTL4:G0b_delivery"],
              ["NOGO1M:no_go", "JCL1M:J1_four_exits", "JCL1M:J6_one_exit_is_not_enough", "GTL4M:TWIN_G0b_glue",
               "GTL4M:TWIN_G0b_delivery"],
              "logic cited (NOGO1's H1-H12 are lane results; 'rule 6 derived => a route' is JCL1's member sense, not "
              "a theorem). Beside, not the table's word: FBR1 A3 at P9 reads neither word literally (GTL4 MISMATCH, "
              "reading-dependent): WAITS ON GTL4's P1 and P2 (GTL4P:P1_G0b_A3, GTL4P:P2_G0b_check)"))
    for g in ("G1", "G2", "G3", "G4"):
        R.append((g, "FAILS" if g == "G2" else "PASSES", "-", CERT, [g1(g)], [g1t(g)], "GTL1"))
    R.append(("G5", "PASSES", "-", CERT,
              ["GTL2:G5_psi_momentum", "GTL2:G5_phi_momentum", "GTL2:G5_P_momenta", "GTL2:G5_slip_zero",
               "GTL2:G5_source_needed", "GTL2:G5_hedgehog", "GTL2:G5_slip_%s" % s],
              ["GTL2M:TWIN_G5_slip_zero", "GTL2M:TWIN_G5_slip_%s" % s],
              "at the record's scope (GTL2's H1-H3: static, spherical, O(GM), vacuum). Sub-claim not certified: "
              "the mass ratio 6.5e-5 has no frozen line, WAITS ON GTL3's P5r (GTL3P:G5r_under_P5r_%s); "
              "GTL3 counted G5 without it" % s))
    R.append(("G6", "PASSES", "-", CERT, [g1("G6")], [g1t("G6")], "GTL1; a pass by construction"))
    R.append(("G7", "PASSES", "-", WAITS, ["GTL3P:G7_under_P7"], ["GTL3PM:TWIN_G7_under_P7"],
              "no frozen line: GTL3's P7 (the field list) is PROPOSED, not adopted; the PROPOSED theorem is not a "
              "certificate"))
    R.append(("G8", "FAILS", "PASSES; G8c " + G8A, WAITS,
              ["GTL3:G8_word", "GTL3:revised_words_%s" % s, "GTL3:count_revised_%s" % s, "GTL3:revised_carries_both",
               "GTL3:dropping_A_is_another_table", "GTL1:G8_%s_word" % s],
              ["GTL3M:TWIN_G8_word", "GTL3M:TWIN_revised_carries_both", "GTL1M:TWIN_G8_%s_word" % s],
              "aggregation certified (GTL3; GTL1's G8_%s_word certifies the frozen FAILS, superseded by the "
              "decision); the word rests on G8b, which WAITS ON whether H2N5's discretised certificate counts" % s))
    R.append(("G8a", "PASSES", "-", CUSH,
              ["GTL3:G8a_KQ_second", "GTL3:G8a_kin_entries", "GTL3:G8a_sigma_eliminated", "GTL3:G8a_tensor_minkowski"],
              ["GTL3M:TWIN_G8a_kin_entries", "GTL3M:TWIN_G8a_sigma_eliminated"],
              "FRW and Minkowski tensor sector; Minkowski scalar sector and other backgrounds not in Lean (GTL3)"))
    R.append(("G8b", "NOT DECIDED", "PASSES, with limits L1-L5", WAITS,
              ["H2N5:C1_chain", "H2N5:C2_chain_from_Y", "H2N5:Cont_inverse_step", "H2N5:Cont_chain",
               "H2N5:Td_assembly"],
              ["H2N5M1:C1_chain", "H2N5M2:C1_chain", "H2N5M3:Cont_inverse_step"],
              "H2N5: CHAIN CERTIFIED (DISCRETISED), CODE LINK CHECKED (numerically, not in Lean); continuum step "
              "under hypotheses H-W, H-R, H-T. Owner line: whether this discretised certificate counts. GTL3 listed "
              "three routes ('one of these is needed'); H2N5 meets its items 2 and 3, not item 1"))
    R.append(("G8c", "FAILS", "PASSES by criterion B; " + G8A, CITED,
              ["SV2C:tau_advances", "SV2C:chain_advances", "SV2C:luminal_return", "GTL3:revised_carries_both",
               "GTL4:G8cA_%s" % s, "GTL4:G8cA_label", "GTL4:G8c_aniso_%s" % s],
              ["SV2CM:tau_advances_spacelike", "SV2CM:chain_any_sign", "SV2CM:luminal_return_zero",
               "GTL4M:TWIN_G8cA_%s" % s, "GTL4M:TWIN_G8c_aniso_%s" % s],
              "criterion B CITED (SV2: Lean does not state that form B's signals meet its hypotheses); criterion A's "
              "FAILS CERTIFIED UNDER STATED HYPOTHESES (GTL4: AC18's v3s system at mu_K = 0 stands for form B at P9)"))
    R.append(("G9", "PASSES", "-", CUSH, [g1("G9"), "GTL2:G9_alpha1_%s" % s],
              [g1t("G9"), "GTL2M:TWIN_G9_alpha1_%s" % s],
              "alpha-hat1 = alpha1, beta = 0 from A22 / C8, Shao & Wex provenance: not tested (GTL3 LEDGER)"))
    R.append(("G10", "FAILS", "-", CERT, ["GTL1:G10_%s_word" % s], ["GTL1M:TWIN_G10_%s_word" % s],
              "aggregation; rests on G10d (CERTIFIED)" + (" and G10b (CERTIFIED)" if ft == "c" else "")))
    R.append(("G10a", "PASSES", "-", CERT, [g1("G10a")], [g1t("G10a")], "GTL1"))
    R.append(("G10b", "FAILS" if ft == "c" else "PASSES", "-", CERT, [g1("G10b")], [g1t("G10b")], "GTL1"))
    R.append(("G10c", "FAILS", "-", CUSH,
              ["GTL4:G10c_AGC_%s" % s, "GTL4:G10c_Malin_%s" % s, "GTL4:G10c_Malin_SV4_%s" % s,
               "GTL4:G10c_HUD_%s" % s, "GTL5:G10c_HUD_word_%s" % s, "GTL5:G10c_HUD_table_number"],
              ["GTL4M:TWIN_G10c_AGC_%s" % s, "GTL4M:TWIN_G10c_Malin_%s" % s, "GTL5M:TWIN_G10c_HUD_word_%s" % s],
              "the word rests on AGC 114905 (Newtonian reading of the field) and Malin 1. HUD sub-claim: HIW1's "
              "frozen word NO VERDICT CERTIFIED (GTL5); the HUD medians (-0.65 canonical, -0.686 alt) as deciding "
              "numbers: NOT CERTIFIED, no frozen line maps them to FAIL"))
    R.append(("G10d", "FAILS", "-", CERT, [g1("G10d")], [g1t("G10d")], "GTL1; a line fail, not a significant one"))
    R.append(("G11", "FAILS", "-", CERT, ["GTL1:G11_%s_word" % s], ["GTL1M:TWIN_G11_%s_word" % s],
              "aggregation; rests on G11a (CERTIFIED)"))
    R.append(("G11a", "FAILS", "-", CERT,
              ["FBL1:fbr1_every_stage_beyond_line_%s" % ft, "GTL1:G11a_%s_outer_group" % s],
              ["FBL1M:fbr1_every_stage_beyond_line_%s" % ft, "GTL1M:TWIN_G11a_%s_outer_group" % s],
              "GTL1 with FBL1 cited"))
    R.append(("G11b", "NOT DECIDED", "-", CUSH,
              ["GTL4:G11b_row12_KA3b", "GTL4:G11b_word"] +
              (["GTL4:G11b_row13_KAN_canonical"] if ft == "c" else []) + ["GTL5:G11b_row13_label_%s" % s],
              ["GTL4M:TWIN_G11b_row12_KA3b", "GTL4M:TWIN_G11b_word", "GTL5M:TWIN_G11b_row13_label_%s" % s],
              "NO VERDICT -> NO POWER is the owner's placement of 2026-11-29 (a decision, not arithmetic)" +
              ("; row 13 on alt: RGK1's frozen run completed by GTL5 (rgk1_one1.py resumed unchanged)" if ft == "a"
               else "")))
    R.append(("G11c", "PASSES", "-", CERT, [g1("G11c")], [g1t("G11c")], "GTL1; weak power"))
    R.append(("G12", "PASSES", "-", CERT,
              ["DR4RES1:lfl1_vector_%s" % s, "DR4RES1:mwb1_vector_%s" % s, "GTL1:G12_%s_rule" % s],
              ["DR4RES1M:lfl1_vector_%s" % s, "GTL1M:TWIN_G12_%s_rule" % s],
              "GTL1 by citation + rule; a pass by the letter, without power"))
    R.append(("G13", "FAILS", "-", CERT, ["GTL1:G13_%s_word" % s], ["GTL1M:TWIN_G13_%s_word" % s],
              "aggregation; rests on G13a (CERTIFIED)"))
    R.append(("G13a", "FAILS", "-", CERT, [g1("G13a")], [g1t("G13a")], "GTL1"))
    R.append(("G13b", "NOT DECIDED", "-", CUSH, ["GTL4:G13b_lines", "GTL4:G13b_word"],
              ["GTL4M:TWIN_G13b_lines", "GTL4M:TWIN_G13b_word"], "row 15's hydrostatic mass (untested)"))
    R.append(("G13c", "NOT DECIDED", "-", CUSH, ["GTL4:G13c_brackets", "GTL4:G13c_word"],
              ["GTL4M:TWIN_G13c_brackets", "GTL4M:TWIN_G13c_word"], "the stripped gas, measured by nothing"))
    R.append(("G13d", "NOT DECIDED", "-", CUSH, ["GTL4:G13d_row18", "GTL4:G13d_word"],
              ["GTL4M:TWIN_G13d_row18", "GTL4M:TWIN_G13d_word"],
              "row 17's NO POWER quotes no line; NOT EVALUABLE -> NO POWER is a placement"))
    R.append(("G14", "PASSES", "-", WAITS,
              ["GTL3P:G14_under_P14a", "GTL3P:G14_under_P14b_%s" % s, "GTL2:G14_shared_H0free", "GTL2:G14_tied_%s" % s],
              ["GTL3PM:TWIN_G14_under_P14a", "GTL3PM:TWIN_G14_under_P14b_%s" % s],
              "PASSES BY CONSTRUCTION, no frozen line: P14a reads PASSES, P14b reads not PASSES (the owner's choice "
              "decides the word); GTL2's theorems are partial"))
    R.append(("G15", "NOT DECIDED", "-", CERT, ["DR4RES1:wb_label_%s" % s, "DR4RES1:wb_R_label"],
              ["DR4RES1M:wb_label_%s" % s, "DR4RES1M:wb_R_label"], "GTL1 by citation; label UNDECIDED"))
    R.append(("R25", "FAILS", "-", CUSH, ["GTL4:R25_%s_KL1" % s, "GTL4:R25_%s_P4" % s],
              ["GTL4M:TWIN_R25_%s_KL1" % s, "GTL4M:TWIN_R25_%s_P4" % s],
              "KL1's word counts because its twin TW-L bites (quoted); the exact junction"))
    if ft == "c":
        R.append(("R21", "PASSES", "-", CERT, ["GTL3:R21_canonical"], ["GTL3M:TWIN_R21_canonical"], "GTL3; the older gate"))
    else:
        R.append(("R21", "FAILS", "-", CERT, ["GTL4:R21_alt"], ["GTL4M:TWIN_R21_alt"], "GTL4; the older gate"))
    R.append(("R36", "FAILS", "-", CUSH,
              ["GTL4:R36_%s" % s, "GTL5:R36_row_%s" % s, "GTL5:R36_NGC147_%s" % s, "GTL5:R36_IC1613_%s" % s,
               "GTL5:R36_NGC147_%s_s_formula" % s, "GTL5:R36_IC1613_%s_s_formula" % s],
              ["GTL4M:TWIN_R36_%s" % s, "GTL5M:TWIN_R36_row_%s" % s, "GTL5M:TWIN_R36_NGC147_%s" % s,
               "GTL5M:TWIN_R36_IC1613_%s" % s],
              "all four objects now certified (NGC 147 and IC 1613 by GTL5 from rb2.json); the shared estimator, "
              "M/L 2 and no gas term are untested"))
    R.append(("RKZ", "FAILS", "-", CUSH, ["GTL4:RKZ_%s" % s], ["GTL4M:TWIN_RKZ_%s" % s],
              "P4's v3 AQUAL disc stands for form B's Milky Way rows (carried)"))
    return R


def main():
    out = ["# GTL5 INDEX: every row of form B's gate table, per footing, and where it is certified in Lean", "",
           "> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a",
           "> gravitating field component, never a particle. This index changes no gate word, relabels nothing and adopts",
           "> nothing. A certificate checks the step from the quoted numbers to the word. It does not check the numbers,",
           "> the physics, the data or the code that produced them.", "",
           "Counts for form B by decision (the owner's G8 package, `closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md`):",
           "**10 PASSES / 5 FAILS / 1 NOT DECIDED** on each footing. G8 and G8c read PASSES by that decision; criterion A",
           "(the light cone) reads FAILS for G8c and is printed beside it; criterion B was chosen after grading. The frozen",
           "table (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`) reads 9 / 6 / 1.", "",
           "Statuses, weakest first: NOT CERTIFIED < WAITS ON AN OWNER LINE < CITED < CERTIFIED UNDER STATED HYPOTHESES <",
           "CERTIFIED. A gate line carries the weaker of its aggregation theorem and the sub-rows its word rests on.",
           "`gtl5_index_check.py` checks every theorem and twin named here, compiles every file today, and checks the words",
           "against TABLE.md and the decision (`gtl5_index_check.out`).", "",
           "## Files (key: path, role)", "", "| key | path | role |", "|---|---|---|"]
    out += ["| %s | `%s` | %s |" % f for f in FILES]
    out += ["", "## The index", "",
            "| row | footing | table word | word by decision | status | theorems | twins | note |",
            "|---|---|---|---|---|---|---|---|"]
    for ft in ("c", "a"):
        for r in rows(ft):
            row, tw, dw, st, th, twi, note = r
            out.append("| %s | %s | %s | %s | %s | %s | %s | %s |" % (
                row, S(ft), tw, dw, st, ", ".join("`%s`" % x for x in th), ", ".join("`%s`" % x for x in twi), note))
    out += ["", "## Counts by status (per footing; printed by the check, never pooled)", "",
            "See `gtl5_index_check.out`.", "",
            "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.", ""]
    open(os.path.join(HERE, "GTL5_INDEX.md"), "w").write("\n".join(out))
    print("GTL5_INDEX.md written: %d rows" % (2 * len(rows("c"))))


if __name__ == "__main__":
    main()
