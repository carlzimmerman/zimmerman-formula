#!/usr/bin/env python3
"""GTL2 sources: every fact the lane uses, read at the pinned commit by path and line, with sha256 of each file.

Each fact: id, item, path, line, excerpt (verbatim substring of the line, <= 20 words), value_str (substring of the
excerpt), value (exact rational as a string, or null for a word fact), role. Writes gtl2_facts.json.
Run: python3 gtl2_sources.py [--facts <out path>] [--plant]   (--plant: one wrong source line, for the audit twin)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import subprocess, hashlib, json, os, sys
from fractions import Fraction

PIN = "38e43279fa41ac1426fe07b412bdadef81271d9f"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

TABLE = "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md"
ARA3C = "closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md"
W1 = "rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py"
V3WR = "rebuild_2026_10_22/V3W_v3s_weak_spots/README.md"
V3WC = "rebuild_2026_10_22/V3W_v3s_weak_spots/FROZEN_CRITERIA.md"
QXC = "closure_2026_11_06/QX19_one_action_scorecard/FROZEN_CRITERIA.md"
QXO = "closure_2026_11_06/QX19_one_action_scorecard/qx19.out"
AX1 = "rebuild_2026_10_22/AX1_action_for_law/v3s/README.md"
V3SF = "covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md"
CFG291 = "campaign_fresh_gravity/CFG291_khronon_binary_pulsar/FROZEN_CRITERIA.md"
DOOR11 = "campaign_fresh_gravity/closure_map/DOOR11_FLOWING_VACUUM_GATES_2026-09-29.md"
CIT = "citations/works/shao-2012-new-tests-of-local-lorentz-invariance-of-gravity.md"
CSAC = "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/FROZEN_CRITERIA.md"
CSAR = "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md"
BCS1 = "closure_2026_11_15/BCS1_bounded_closure_statement/BOUNDED_CLOSURE_STATEMENT.md"
PI6 = "closure_2026_11_07/OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND.md"
FFB = "closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md"

# (id, item, path, line, excerpt, value_str, value or None, role)
F = [
    # ---------------- G5
    ("G5_word", "G5", TABLE, 44, "Psi_1 = Phi_1 exactly at O(GM), derived", "Psi_1 = Phi_1", None, "row number column"),
    ("G5_def", "G5", ARA3C, 43, "light and matter see one potential, derived", "one potential", None, "gate line"),
    ("G5_H1_LP", "G5", W1, 50, "- Wfun(uP) - gLuse / 2 * Smod ** 2)", "Smod ** 2", None, "H1: record's P-sector Lagrangian line"),
    ("G5_H1_LGR", "G5", W1, 44, "(sp.diff(Psi, r) ** 2 - 2 * sp.diff(Phi, r) * sp.diff(Psi, r)) / (8 * sp.pi * G)", "8 * sp.pi * G", None, "H1: record's GR Lagrangian line"),
    ("G5_H1_O1", "G5", W1, 104, "the Psi equation is (r^2 (Phi1 - Psi1)')' = 0 with no source", "with no source", None, "H1 as the record states it"),
    ("G5_H2", "G5", V3WR, 32, "The Ψ equation is (r²(Φ₁ − Ψ₁)′)′ = 0, with no source", "with no source", None, "H2: no source"),
    ("G5_H3", "G5", W1, 116, "regular, decaying homogeneous parts dropped (no Psi source at r = 0)", "decaying homogeneous parts dropped", None, "H2/H3: homogeneous parts"),
    ("G5_V3W_word", "G5", V3WR, 33, "So Ψ₁ = Φ₁ and **γ = 1 exactly at O(GM)**", "Ψ₁ = Φ₁", None, "the record's derived statement"),
    ("G5_gL", "G5", W1, 30, "gL = K * Lst ** 2 / 2", "2", "2", "gamma_L = K L*^2 / 2 (divisor)"),
    ("G5_p0", "G5", W1, 91, "p0 = m / Lst ** 2", "p0 = m / Lst ** 2", None, "hedgehog amplitude"),
    ("G5_phi1", "G5", W1, 93, "phi1 = -m / r + (0 if MUT else p0) * r", "phi1 = -m / r", None, "hedgehog potential"),
    ("G5_P1", "G5", W1, 95, "P1 = (m / r ** 2 if MUT else p0) / K", "p0) / K", None, "hedgehog covector"),
    ("G5_blend_f0", "G5", QXO, 8, "C5 PASS f(0) = f'(0) = 0 exactly", "f(0) = f'(0) = 0", None, "blend class F(0) = F'(0) = 0"),
    ("G5_blend_col", "G5", QXC, 13, "Column 2 is v3s with the same blend and b = rho_DE.", "v3s", None, "QX19 column = form B's action"),
    ("G5_slip_line", "G5", QXC, 32, "must be < 1e-6.", "1e-6", "1e-6", "frozen slip line"),
    ("G5_slip_can", "G5", QXO, 25, "C2 [v3s/canonical]: worst blend slip (non-div / rho_tot, divergence deflection / g) = 3.65e-15", "3.65e-15", "3.65e-15", "slip, canonical"),
    ("G5_slip_alt", "G5", QXO, 26, "C2 [v3s/alt]: worst blend slip (non-div / rho_tot, divergence deflection / g) = 5.87e-15", "5.87e-15", "5.87e-15", "slip, alt"),
    ("G5_ratio", "G5", V3WR, 22, "v3s predicts M_lens/M_dyn = 1 to ≤ 6.5e-5 (at 310 kpc).", "6.5e-5", "6.5e-5", "mass ratio (no line)"),
    ("G5_ratio_noline", "G5", V3WC, 78, "so the predicted ratio is 1 up to that bound.", "up to that bound", None, "no frozen line for the predicted ratio"),
    # ---------------- G9 alpha1
    ("G9_word", "G9", TABLE, 51, "alpha1 = alpha2 = 0 at PPN order at beta = 0", "alpha1 = alpha2 = 0", None, "row number column"),
    ("G9_def", "G9", ARA3C, 47, "computed for the family's action, within published bounds", "within published bounds", None, "gate line"),
    ("G9_AX1", "G9", AX1, 12, "P: α1 = α2 = 0 at β = 0, γ = 1", "α1 = α2 = 0", "0", "derived value alpha1"),
    ("G9_resid", "G9", V3SF, 60, "PASS: α₁ = α₂ = 0 at PPN order for every β; residuals ≤ 3.6e-10", "3.6e-10", "3.6e-10", "residual"),
    ("G9_SW_lo", "G9", CFG291, 153, "-3.5e-5 < alpha-hat1 < 3.3e-5 (Shao & Wex 2012);", "-3.5e-5", "-3.5e-5", "bound, lower"),
    ("G9_SW_hi", "G9", CFG291, 153, "-3.5e-5 < alpha-hat1 < 3.3e-5 (Shao & Wex 2012);", "3.3e-5", "3.3e-5", "bound, upper"),
    ("G9_LLR_c", "G9", CFG291, 154, "alpha1 = (-0.7 +/- 1.8)e-4 (LLR, secondary);", "-0.7", "-0.7e-4", "LLR central (x 1e-4)"),
    ("G9_LLR_s", "G9", CFG291, 154, "alpha1 = (-0.7 +/- 1.8)e-4 (LLR, secondary);", "1.8", "1.8e-4", "LLR sigma (x 1e-4)"),
    ("G9_flag", "G9", DOOR11, 22, "the data chat verifies the numbers from their sources before scoring", "verifies the numbers", None, "provenance flag on the number"),
    ("G9_cite", "G9", CIT, 5, "**Verified against:** Crossref (publisher record), 2026-09-28", "Crossref", None, "citation record verified (reference, not the number)"),
    # ---------------- G14
    ("G14_word", "G14", TABLE, 68, "by construction: the share 5.41 is fitted to the CMB", "by construction", None, "row number column"),
    ("G14_def", "G14", ARA3C, 52, "the record's CMB rows for the family's content", "CMB rows", None, "gate line (no number)"),
    ("G14_share", "G14", TABLE, 12, "5.41 times the baryons counted once", "5.41", "5.41", "form B's share"),
    ("G14_BCS1", "G14", BCS1, 123, "LCDM reads 3732.7550 and form B 3732.7558", "3732.7558", "3732.7558", "TABLE's quoted pair"),
    ("G14_line_shared", "G14", CSAC, 87, "SHARED: both sides spend the same free numbers on the row and |Delta chi2| <= 0.5.", "0.5", "0.5", "CSA1 frozen SHARED line"),
    ("G14_line_aic", "G14", CSAC, 88, "one side better by Delta AIC > 4 (chi2 + 2 x free numbers spent on that row).", "4", "4", "CSA1 frozen STRONGER line"),
    ("G14_F1A_X", "G14", CSAC, 40, "X 5.4096 for B6", "5.4096", "5.4096", "F1A's fitted share"),
    ("G14_L6P_k", "G14", CSAR, 36, "| L6P (LCDM) | 6 | 3732.7550 |", "6", "6", "LCDM free numbers"),
    ("G14_L6P_chi2", "G14", CSAR, 36, "| L6P (LCDM) | 6 | 3732.7550 |", "3732.7550", "3732.7550", "LCDM chi2"),
    ("G14_B6P_k", "G14", CSAR, 37, "| B6P (form B) | 6 | 3732.7558 |", "6", "6", "form B (H0 free) free numbers"),
    ("G14_B6P_chi2", "G14", CSAR, 37, "| B6P (form B) | 6 | 3732.7558 |", "3732.7558", "3732.7558", "form B (H0 free) chi2"),
    ("G14_B6P_wb", "G14", CSAR, 37, "| 3732.7558 | 0.022541 | 0.117521 | 5.2137 |", "0.022541", "0.022541", "omega_b"),
    ("G14_B6P_wc", "G14", CSAR, 37, "| 3732.7558 | 0.022541 | 0.117521 | 5.2137 |", "0.117521", "0.117521", "omega_c"),
    ("G14_B6P_X", "G14", CSAR, 37, "| 3732.7558 | 0.022541 | 0.117521 | 5.2137 |", "5.2137", "5.2137", "X"),
    ("G14_B5c_k", "G14", CSAR, 41, "| B5c (tied, canonical) | 5 | 3740.1571 |", "5", "5", "tied canonical free numbers"),
    ("G14_B5c_chi2", "G14", CSAR, 41, "| B5c (tied, canonical) | 5 | 3740.1571 |", "3740.1571", "3740.1571", "tied canonical chi2"),
    ("G14_B5c_wb", "G14", CSAR, 41, "| 3740.1571 | 0.022357 | 0.120942 | 5.4096 |", "0.022357", "0.022357", "omega_b"),
    ("G14_B5c_wc", "G14", CSAR, 41, "| 3740.1571 | 0.022357 | 0.120942 | 5.4096 |", "0.120942", "0.120942", "omega_c"),
    ("G14_B5c_X", "G14", CSAR, 41, "| 3740.1571 | 0.022357 | 0.120942 | 5.4096 |", "5.4096", "5.4096", "X"),
    ("G14_B5a_k", "G14", CSAR, 42, "| B5a (tied, alt) | 5 | 3740.2221 |", "5", "5", "tied alt free numbers"),
    ("G14_B5a_chi2", "G14", CSAR, 42, "| B5a (tied, alt) | 5 | 3740.2221 |", "3740.2221", "3740.2221", "tied alt chi2"),
    ("G14_B5a_wb", "G14", CSAR, 42, "| 3740.2221 | 0.022347 | 0.120926 | 5.4112 |", "0.022347", "0.022347", "omega_b"),
    ("G14_B5a_wc", "G14", CSAR, 42, "| 3740.2221 | 0.022347 | 0.120926 | 5.4112 |", "0.120926", "0.120926", "omega_c"),
    ("G14_B5a_X", "G14", CSAR, 42, "| 3740.2221 | 0.022347 | 0.120926 | 5.4112 |", "5.4112", "5.4112", "X"),
    ("count_passes", "count", TABLE, 149, "PASSES: G1, G3, G4, G5, G6, G7, G9, G12, G14 (9).", "9", "9", "number of PASSES gates"),
    # ---------------- G7
    ("G7_word", "G7", TABLE, 46, "cold dark energy is a gravitating field component", "gravitating field component", None, "row number column"),
    ("G7_def", "G7", ARA3C, 45, "no particle species", "no particle species", None, "gate line"),
    ("G7_action", "G7", V3WC, 16, "W(K|P|) − (γ_L/2)[max(D_iP^i, 0)]² ] + S_m", "S_m", None, "v3s action as written"),
    ("G7_fields", "G7", V3WC, 18, "with τ = t on static backgrounds, N = e^Φ the lapse,", "τ = t", None, "khronon field"),
    ("G7_P", "G7", V3WC, 19, "covector, K = 4πG/c²,", "covector", None, "spatial covector P"),
    ("G7_blend", "G7", PI6, 11, "**v3s's stiffness is the blend.**", "the blend", None, "stiffness = Pi^6 blend"),
    ("G7_cold", "G7", CSAR, 4, "falling-clock state of form B's field), no particle.", "falling-clock state", None, "cold component = a state of the clock field"),
    ("G7_owner", "G7", FFB, 11, "cosmic amount, never a particle) clumps everywhere.", "never a particle", None, "owner decision"),
    ("G7_v3sf", "G7", V3SF, 8, "No dark-matter particle.", "No dark-matter particle.", None, "verdict line"),
]


def show(path):
    return subprocess.run(["git", "show", f"{PIN}:{path}"], cwd=ROOT, capture_output=True, check=True).stdout


def main():
    out = os.path.join(HERE, "gtl2_facts.json")
    if "--facts" in sys.argv:
        out = sys.argv[sys.argv.index("--facts") + 1]
    facts = list(F)
    if "--plant" in sys.argv:       # planted wrong source line (audit twin)
        facts = [f if f[0] != "G5_slip_alt" else (f[0], f[1], f[2], 25, *f[4:]) for f in facts]
    shas, rows, bad = {}, [], 0
    for fid, item, path, line, exc, vs, val, role in facts:
        raw = show(path)
        shas[path] = hashlib.sha256(raw).hexdigest()
        text = raw.decode().split("\n")[line - 1]
        ok_sub = exc in text
        ok_words = len(exc.split()) <= 20
        ok_vs = vs in exc
        ok_val = True
        if val is not None:
            try:
                v = Fraction(val) if "e" not in val else Fraction(val.split("e")[0]) * Fraction(10) ** int(val.split("e")[1])
                ok_val = True
            except Exception:
                ok_val = False
        ok = ok_sub and ok_words and ok_vs and ok_val
        bad += not ok
        rows.append(dict(id=fid, item=item, path=path, line=line, excerpt=exc, value_str=vs, value=val, role=role,
                         checks=dict(substring=ok_sub, words_le_20=ok_words, value_in_excerpt=ok_vs, value_parses=ok_val)))
        print(f"{'OK ' if ok else 'BAD'} {fid:16s} {path}:{line}")
    json.dump(dict(pin=PIN, sha256=shas, facts=rows), open(out, "w"), indent=1, ensure_ascii=False)
    print(f"{len(rows)} facts, {bad} bad, {len(shas)} files; written {os.path.basename(out)}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
