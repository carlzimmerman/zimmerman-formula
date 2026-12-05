#!/usr/bin/env python3
"""GTL3 facts: every number and word the Lean files and the ledger use, with path:line at the pin and a verbatim
excerpt of at most 20 words, checked against `git show 21f11e37cc:<path>`; the sha256 of each file at the pin.

    python3 gtl3_sources.py     # writes gtl3_facts.json; exit 0 iff every fact checks
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import subprocess
import sys

PIN = "21f11e37cc"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()

DEC = "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md"
TAB = "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md"
ARA3 = "closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md"
ARA2 = "closure_2026_12_03/ARA2_bare_law_relativistic_action/FROZEN_CRITERIA.md"
W1 = "rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py"
V3W = "rebuild_2026_10_22/V3W_v3s_weak_spots/README.md"
V3WC = "rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md"
FT = "closure_2026_11_07/FINAL_THEORY_2026_11_07.md"
C5 = "covariant_push_2026_10_22/C5_health/README.md"
C5OUT = "covariant_push_2026_10_22/C5_health/c5_health.out"
CF = "closure_2026_11_06/CLOSURE_FINAL.md"
XJ1 = "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/RESULT.md"
F6 = "closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md"
FRZ1 = "closure_2026_11_10/FRZ1_forest_redistribution_at_z/FROZEN_CRITERIA.md"
JNT2 = "closure_2026_11_13/JNT2_crossing_speed_joint/FROZEN_CRITERIA.md"
SC = "closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md"
CSAR = "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md"
CSAF = "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/FROZEN_CRITERIA.md"
OD = "closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md"
SV2L = "fable_independent_2026/lean_2026/SV2_causality.lean"

# (id, path, line, excerpt, value_str, value (exact decimal string or None), role)
FACTS = [
    # counts
    ("cnt_pass", DEC, 51, "Counts on both footings become 10 PASSES", "10", "10", "PASSES gates after the decision"),
    ("cnt_fail", DEC, 51, "G12, G14), 5 FAILS", "5", "5", "FAILS gates after the decision"),
    ("cnt_nd", DEC, 52, "1 NOT DECIDED (G15).", "1", "1", "NOT DECIDED gates after the decision"),
    ("cnt_pass_old", TAB, 149, "PASSES: G1, G3, G4, G5, G6, G7, G9, G12, G14 (9).", "9", "9", "PASSES before"),
    ("cnt_fail_old", TAB, 149, "FAILS: G0, G2, G8, G10, G11, G13 (6).", "6", "6", "FAILS before"),
    ("rule", TAB, 26, "if any sub-row reads FAILS (the criteria: a family dies at the first FAILS), else NOT DECIDED",
     "FAILS", None, "reading rule"),
    ("rule2", TAB, 27, "decided, else PASSES.", "PASSES", None, "reading rule (end)"),
    # G8 decision
    ("G8c_B", DEC, 37, "Graded by criterion B, one global time with no closed signal loops: **PASSES**.", "PASSES", None,
     "G8c criterion B word"),
    ("G8c_A", DEC, 38, "Criterion A, the light cone, reads **FAILS** for form B", "FAILS", None, "G8c criterion A word"),
    ("G8c_after", DEC, 40, "row had been graded** under criterion A", "graded", None, "chosen after grading"),
    ("G8b_word", DEC, 45, "**PASSES, with limits.**", "PASSES", None, "G8b word"),
    ("G8a_word", DEC, 50, "G8a PASSES (unchanged)", "PASSES", None, "G8a word"),
    ("G8_word", DEC, 51, "it: G8 reads PASSES.", "PASSES", None, "G8 word"),
    ("G8c_tau", CF, 66, "tau-ordering: PASS (one global time, no closed signal loops).", "PASS", None,
     "criterion B result in the record"),
    ("G8c_cone", CF, 66, "Light-cone: FAIL.", "FAIL", None, "criterion A result in the record"),
    ("G8c_SV2", SV2L, 3, "signalling loops for every observer.", "loops", None, "SV2_causality's statement (cited)"),
    # G0a
    ("G0a_def", ARA3, 38, "the action is written and its static weak-field limit is derived, not assumed", "derived",
     None, "G0 line (G0a's part)"),
    ("G0a_row", TAB, 38, "the static spherical limit reduced exactly by sympy", "sympy", None, "G0a row"),
    ("G0a_W", W1, 40, "return (a0 ** 2 / K) * (-u / a0 - sp.log(1 - u / a0))", "sp.log", None, "the record's W"),
    ("G0a_LGR", W1, 44, "L_GR = r ** 2 * sp.exp(Phi - Psi) * (sp.diff(Psi, r) ** 2 - 2 * sp.diff(Phi, r)",
     "L_GR", None, "the record's GR part"),
    ("G0a_LP", W1, 50, "(sp.exp(2 * Psi) * Pr * sp.diff(Phi, r) - Wfun(uP)",
     "Wfun(uP)", None, "the record's P part"),
    ("G0a_screen", W1, 49, "gLuse = 0 if MUT else gL", "gLuse", None, "the record's switch for the screening term"),
    ("G0a_vac", W1, 96, "Lam: 0, muK: 0}", "muK: 0", None, "Lambda = mu_K = 0 in the record's expansion"),
    ("G0a_hedge", V3W, 34, "p = m/L★² (K3, residual 0).", "m/L★²", None, "flux normalisation by the exterior mass"),
    ("G0a_slip", V3W, 33, "So Ψ₁ = Φ₁ and **γ = 1 exactly at O(GM)**", "Ψ₁ = Φ₁", None, "zero slip (GTL2 G5)"),
    ("G0a_law", FT, 10, "a0 = (1/2) c sqrt(G rho_DE)", "a0", None, "the scale"),
    ("G0a_lawform", TAB, 11, "the law g^2 / (a0 + g) = g_N", "g^2 / (a0 + g) = g_N", None, "the law"),
    # G8a
    ("G8a_def", ARA2, 59, "PASSES iff no kinetic term has the wrong sign.", "wrong sign", None, "H1 line"),
    ("G8a_KQ", FT, 22, "K(Q) = mu_K^2 (Q - 1)^2", "mu_K^2 (Q - 1)^2", None, "the record's K(Q)"),
    ("G8a_eta0", C5, 18, "β = 0 and η = 0 **exactly**.", "η = 0", None, "v3s has beta = eta = 0"),
    ("G8a_KinB", C5OUT, 31, "Matrix([[Kq2*a_**3/(4*H**2*K*Nb_**3), 0], [0, a_*eta*k**2/(2*Nb_)]])", "Kq2", None,
     "the record's printed beta = 0 kinetic matrix"),
    ("G8a_WKB", C5, 7, "on any background tested where the frozen-coefficient (WKB) expansion", "WKB", None,
     "the record's scope"),
    ("G8a_omega0", C5, 11, "The ω = 0 (linear-in-t) mode has **positive** energy at every k.", "positive", None,
     "Minkowski scalar sector (record, not Lean)"),
    ("G8a_tensor", C5, 9, "Only the 2 tensor modes propagate, at c.", "tensor", None, "record's tensor statement"),
    # R21
    ("R21_val", XJ1, 79, "| Ec3 | 2.87 PASS | 6.37 FAIL |", "2.87", "2.87", "canonical, matter level, third caustic"),
    ("R21_val_alt", XJ1, 79, "| Ec3 | 2.87 PASS | 6.37 FAIL |", "6.37", "6.37", "alt (GTL4's row)"),
    ("R21_val6", F6, 72, "| Ec3 | 2.87 PASS | 6.37 FAIL |", "2.87", "2.87", "the adopted form's quote"),
    ("R21_gate", FRZ1, 56, "gate **Delta chi^2 <= 4**", "4", "4", "FRZ1's frozen forest gate"),
    ("R21_gate_JNT2", JNT2, 45, "(FRZ1's gate, FZS1 halo model, Delta chi^2 <= 4)", "4", "4", "JNT2's G1 route"),
    ("R21_gate_XJ1", XJ1, 74, "Matter level, the record's older convention (JNT2's G1 route, gate 4; no gas physics).",
     "4", "4", "XJ1's route and gate"),
    ("R21_sc", SC, 178, "2.87 / 6.37 against the gate at 4", "2.87", "2.87", "scorecard row 21"),
    # G5 ratio
    ("G5r_ratio", V3W, 22, "v3s predicts M_lens/M_dyn = 1 to ≤ 6.5e-5 (at 310 kpc).", "6.5e-5", "6.5e-5",
     "predicted |ratio - 1|"),
    ("G5r_noline", V3WC, 78, "so the predicted ratio is 1 up to that bound.", "up to that bound", None,
     "no frozen line for the ratio"),
    ("G5r_A_can", V3W, 22, "KiDS isolated: A = 1.129 ± 0.206 (+0.6σ).", "0.206", "0.206", "sigma of A, canonical"),
    ("G5r_A_alt", V3W, 22, "**PASS.** A = 1.035 ± 0.187 (+0.2σ)", "0.187", "0.187", "sigma of A, alt"),
    # G14 (CSA1)
    ("G14_def", ARA3, 52, "the record's CMB rows for the family's content", "CMB rows", None, "gate line (no number)"),
    ("G14_shared", CSAF, 87, "SHARED: both sides spend the same free numbers on the row and |Delta chi2| <= 0.5.",
     "0.5", "0.5", "CSA1 SHARED line"),
    ("G14_aic", CSAF, 88, "one side better by Delta AIC > 4 (chi2 + 2 x free numbers spent on that row).", "4", "4",
     "CSA1 STRONGER line"),
    ("G14_L6P_k", CSAR, 36, "| L6P (LCDM) | 6 | 3732.7550 |", "6", "6", "LCDM free numbers"),
    ("G14_L6P_chi2", CSAR, 36, "| L6P (LCDM) | 6 | 3732.7550 |", "3732.7550", "3732.7550", "LCDM chi2"),
    ("G14_B6P_k", CSAR, 37, "| B6P (form B) | 6 | 3732.7558 |", "6", "6", "form B H0-free free numbers"),
    ("G14_B6P_chi2", CSAR, 37, "| B6P (form B) | 6 | 3732.7558 |", "3732.7558", "3732.7558", "form B H0-free chi2"),
    ("G14_B5c_k", CSAR, 41, "| B5c (tied, canonical) | 5 | 3740.1571 |", "5", "5", "tied canonical free numbers"),
    ("G14_B5c_chi2", CSAR, 41, "| B5c (tied, canonical) | 5 | 3740.1571 |", "3740.1571", "3740.1571", "tied canonical"),
    ("G14_B5a_k", CSAR, 42, "| B5a (tied, alt) | 5 | 3740.2221 |", "5", "5", "tied alt free numbers"),
    ("G14_B5a_chi2", CSAR, 42, "| B5a (tied, alt) | 5 | 3740.2221 |", "3740.2221", "3740.2221", "tied alt"),
    ("G14_sc", SC, 181, "| yes, not independent | PASSES TRIVIALLY |", "PASSES TRIVIALLY", None, "scorecard row 23"),
    # G7
    ("G7_def", ARA3, 45, "no particle species", "no particle species", None, "gate line"),
    ("G7_action", FT, 17, "S = (c^3 / 16 pi G) Int sqrt(-g) [ R - 2 J(Y) + 2 K(Q) ]", "R", None,
     "action, gravity and khronon"),
    ("G7_actionP", FT, 18, "- (gamma_L / 2) Int sqrt(-g) F(Pi)  +  S_matter[g, matter]", "S_matter", None,
     "action, stiffness and matter"),
    ("G7_tau", FT, 20, "tau: the khronon (a preferred foliation of spacetime)", "khronon", None, "field tau"),
    ("G7_P", FT, 23, "P: an independent spatial covector", "covector", None, "field P"),
    ("G7_matter", FT, 25, "matter minimally coupled", "matter", None, "S_matter's content is not listed"),
    ("G7_never", OD, 11, "never a particle", "particle", None, "owner's form B decision"),
    ("G7_V3W", V3WC, 16, "W(K|P|) − (γ_L/2)[max(D_iP^i, 0)]² ] + S_m", "S_m", None, "v3s action as written"),
    ("G7_falling", CSAR, 4, "falling-clock state of form B's field), no particle.", "falling-clock", None,
     "the cold component is a state of the clock field"),
]


def main():
    cache, shas, out, bad = {}, {}, [], 0
    for fid, path, line, exc, vstr, val, role in FACTS:
        if path not in cache:
            raw = subprocess.check_output(["git", "show", f"{PIN}:{path}"], cwd=ROOT)
            cache[path] = raw.decode("utf-8").split("\n")
            shas[path] = hashlib.sha256(raw).hexdigest()
        L = cache[path]
        ck = {"line_exists": 1 <= line <= len(L)}
        ck["substring"] = ck["line_exists"] and exc in L[line - 1]
        ck["words_le_20"] = len(exc.split()) <= 20
        ck["value_in_excerpt"] = vstr in exc
        ok = all(ck.values())
        bad += not ok
        out.append({"id": fid, "path": path, "line": line, "excerpt": exc, "value_str": vstr, "value": val,
                    "role": role, "sha256": shas[path], "checks": ck, "ok": ok})
        if not ok:
            print("FACT FAILS", fid, path, line, ck)
    with open(os.path.join(HERE, "gtl3_facts.json"), "w") as f:
        json.dump({"pin": PIN, "facts": out, "files_sha256": shas}, f, indent=1, ensure_ascii=False)
    print(f"{len(out)} facts, {len(shas)} files, {bad} failing")
    sys.exit(1 if bad else 0)


main()
