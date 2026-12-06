#!/usr/bin/env python3
"""EQN1 sources (DRAFT, NOT PUBLISHED): every number and quoted word the note "One Postulate for the Galaxy Acceleration
Scale" uses, read with `git show PIN:path` from committed files at the origin commit PIN. No value is typed in: each read
fact is found by a regex on one line of its source; the fact records path, line, the verbatim excerpt and PIN.
Derived facts are computed here in SI from the read constants, and name the facts they come from.

Run from anywhere: `python3 -I -B EQN1_sources.py` writes EQN1_facts.json beside this file and prints a summary.
Stdlib only. Reads git; writes one file. Interprets nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json, math, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PIN = "5aec09fa8e97e2021ae64fd979d9bf7ecbd8f64e"   # origin/main when the kit was started (2026-12-06)

VNT1 = "closure_2026_11_20/VNT1_oort_comets_form_b/vnt1.py"
TCN1 = "closure_2026_12_01/TCN1_theta_coupled_khronon_nogo/RESULT.md"
CFG493 = "campaign_fresh_gravity/CFG493_kappa_combined/README.md"
KAP1 = "closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/RESULT.md"
GTL1 = "closure_2026_12_04/GTL1_gate_table_in_lean/LEDGER.md"
TABLE = "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md"
KFP1 = "closure_2026_12_03/KFP1_kappa_half_formula_chain/FORMULAS.md"
STR1 = "closure_2026_12_01/STR1_per_steradian_reason/RESULT.md"
KVR1 = "closure_2026_12_03/KVR1_vacuum_energy_rules/RESULT.md"
KDL1 = "closure_2026_12_05/KDL1_kappa_first_principles_long_form/RESULT.md"
OCT1 = "closure_2026_12_06/OCT1_octonionic_structure_on_form_b_fields/RESULT.md"
HOLD1 = "closure_2026_12_06/HOLD1_holding_mechanism_tie_a0_to_lambda/RESULT.md"
ISO1 = "closure_2026_12_01/ISO1_isotropic_c2_over_2l/RESULT.md"
KME1 = "closure_2026_12_03/KME1_premise_mutation_engine/FROZEN_CRITERIA.md"
PAS_REC = "closure_2026_12_02/paper_premise_a_steradian/DEPOSIT_RECORD.md"
PAS_META = "closure_2026_12_02/paper_premise_a_steradian/PAS_premise_a_is_a_unit_2026_v1_0.zenodo.json"
KHS1_REC = "closure_2026_12_03/KHS1_kappa_half_status_note/KHS1_record.json"
KHS1_META = "closure_2026_12_03/KHS1_kappa_half_status_note/KHS1.zenodo.json"
README = "README.md"
RTS1 = "closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md"
AZT1 = "closure_2026_12_03/AZT1_a0_of_z_consistency/RESULT.md"
K322 = "campaign_fresh_gravity/CFG894_kappa_campaign_ledger/KAPPA_ATTEMPTS_LEDGER.md"
NUM = r"([0-9]+(?:\.[0-9]+)?(?:e[+-]?[0-9]+)?)"

# (fact id, path, line regex, group regex applied to that line or None for the whole match, kind)
READ = [
    ("c", VNT1, r"^c = 299792458", r"c = " + NUM + r";", "num"),
    ("G", VNT1, r"^c = 299792458", r"G = " + NUM + r";", "num"),
    ("Mpc", VNT1, r"^c = 299792458", r"Mpc = " + NUM + r";", "num"),
    ("H0_m_s_Mpc", VNT1, r"H0 = 67400 / Mpc", r"H0 = ([0-9]+) / Mpc", "num"),
    ("Omega_L", VNT1, r"^A0 = \{\"canonical\": a0of", r"a0of\(" + NUM + r"\), \"alt\"", "num"),
    ("Omega_alt", VNT1, r"^A0 = \{\"canonical\": a0of", r"\"alt\": a0of\(" + NUM + r"\)", "num"),
    ("a0_formula_line", VNT1, r"^def a0of", r"(return 0\.5 \* c \* math\.sqrt\(3 \* Om \* H0 \*\* 2 / \(8 \* math\.pi\)\))", "str"),
    ("a0_can_record", RTS1, r"Footings never pooled: canonical a0 = ", r"canonical a0 = " + NUM, "num"),
    ("a0_alt_record", RTS1, r"Footings never pooled: canonical a0 = ", r"alt a0 = " + NUM, "num"),
    ("cfg493_can", CFG493, r"Canonical footing .*κ = 0\.417", r"κ = " + NUM + " ±", "num"),
    ("cfg493_can_err", CFG493, r"Canonical footing .*κ = 0\.417", r"± " + NUM, "num"),
    ("cfg493_alt", CFG493, r"Alt footing .*κ = 0\.345", r"κ = " + NUM + " ±", "num"),
    ("cfg493_alt_err", CFG493, r"Alt footing .*κ = 0\.345", r"± " + NUM, "num"),
    ("cfg493_floor_dex", CFG493, r"shared systematics alone still leave", r"\*\*" + NUM + r" dex", "num"),
    ("cfg493_floor_pct", CFG493, r"shared systematics alone still leave", r"dex \(" + NUM + r"%\)", "num"),
    ("kap1_can_best", KAP1, r"^\| canonical \(rho_Lambda\)", r"\| " + NUM + r" \(chi2", "num"),
    ("kap1_can_lo", KAP1, r"^\| canonical \(rho_Lambda\)", r"\) \| " + NUM + r" - [0-9.]+ \| 0\.420", "num"),
    ("kap1_can_hi", KAP1, r"^\| canonical \(rho_Lambda\)", r"\) \| [0-9.]+ - " + NUM + r" \| 0\.420", "num"),
    ("kap1_alt_best", KAP1, r"^\| alt \(rho_total\)", r"\| " + NUM + r" \(chi2", "num"),
    ("kap1_alt_lo", KAP1, r"^\| alt \(rho_total\)", r"\) \| " + NUM + r" - [0-9.]+ \| 0\.350", "num"),
    ("kap1_alt_hi", KAP1, r"^\| alt \(rho_total\)", r"\) \| [0-9.]+ - " + NUM + r" \| 0\.350", "num"),
    ("kap1_limit", KAP1, r"The stellar mass is the limit", r"(The stellar mass is the limit)", "str"),
    ("cfg493_err_dex", CFG493, r"Combined a₀ = 7\.81", r"± " + NUM + r" dex", "num"),
    ("cfg493_verdict", CFG493, r"Verdict as frozen:", r"(CONSISTENT BUT NOT DISCRIMINATING on both footings)", "str"),
    ("cfg493_sig_can", CFG493, r"^  - Canonical: ½ sits at", r"½ sits at " + NUM + "σ", "num"),
    ("cfg493_sig_alt", CFG493, r"^  - Alt: ½ sits at", r"½ sits at " + NUM + "σ", "num"),
    ("cfg493_milgrom_sig", CFG493, r"^  - Canonical: ½ sits at", r"Milgrom's cH₀/2π at " + NUM + "σ", "num"),
    ("cfg493_kernel_lo", CFG493, r"The kernel is the law-definition term", r"by \+" + NUM + r" to", "num"),
    ("cfg493_kernel_hi", CFG493, r"The kernel is the law-definition term", r"to \+" + NUM + r" dex", "num"),
    ("cfg493_kernel_kappa", CFG493, r"The kernel is the law-definition term", r"κ_Λ 0\.417 → " + NUM, "num"),
    ("kap1_after", KAP1, r"A measurement made after the data", r"(A measurement made after the data)", "str"),
    ("kap1_selfbuilt", KAP1, r"Self-built curve$", r"(Self-built curve)", "str"),
    ("kap1_notindep", KAP1, r"^only; not independent of the theory's author", r"(not independent of the theory's author)", "str"),
    ("kap1_env_can_lo", KAP1, r"^\| canonical \(rho_Lambda\)", r"\*\*" + NUM + r" - ", "num"),
    ("kap1_env_can_hi", KAP1, r"^\| canonical \(rho_Lambda\)", r" - " + NUM + r"\*\*", "num"),
    ("kap1_env_alt_lo", KAP1, r"^\| alt \(rho_total\)", r"\*\*" + NUM + r" - ", "num"),
    ("kap1_env_alt_hi", KAP1, r"^\| alt \(rho_total\)", r" - " + NUM + r"\*\*", "num"),
    ("rts1_pass_n", RTS1, r"^- PASSES: G1, G3, G4, G5, G6, G7, G8, G9, G12, G14", r"G14 \(([0-9]+)\);", "num"),
    ("rts1_fail_n", RTS1, r"^- FAILS: G0, G2, G10, G11, G13", r"G13 \(([0-9]+)\);", "num"),
    ("rts1_fail_list", RTS1, r"^- FAILS: G0, G2, G10, G11, G13", r"FAILS: (G0, G2, G10, G11, G13)", "str"),
    ("rts1_nd_n", RTS1, r"^- NOT DECIDED: G15", r"G15 \(([0-9]+)\)", "num"),
    ("rts1_frozen_pass", RTS1, r"FAILS: G0, G2, G8, G10, G11, G13 \(6\)", r"G14 \(([0-9]+)\)\. FAILS", "num"),
    ("rts1_frozen_fail", RTS1, r"FAILS: G0, G2, G8, G10, G11, G13 \(6\)", r"G13 \(([0-9]+)\)", "num"),
    ("rts1_total", RTS1, r"^By decision, it passes 10 of the 16 gates", r"passes [0-9]+ of the ([0-9]+) gates", "num"),
    ("rts1_global", RTS1, r"^By decision, it passes 10 of the 16 gates", r"(graded by one global time)", "str"),
    ("rts1_g0", RTS1, r"^- G0, because rules 5 and 6", r"(rules 5 and 6 are rules, not solutions of the action)", "str"),
    ("rts1_g2", RTS1, r"^- G2, Arm A's", r"(Arm A's wide-binary band)", "str"),
    ("rts1_g10", RTS1, r"^- G10, low-surface", r"(low-surface-brightness discs)", "str"),
    ("rts1_g11", RTS1, r"^- G11, KiDS", r"(KiDS lensing beyond 0\.5 Mpc)", "str"),
    ("rts1_g13", RTS1, r"^- G13, the outer", r"(the outer cluster shear)", "str"),
    ("rts1_noreg", RTS1, r"No registered prediction has come true", r"(No registered prediction has come true)", "str"),
    ("rts1_541", RTS1, r"5\.41 is fitted to the CMB", r"(5\.41 is fitted to the CMB)", "str"),
    ("g2_fails", GTL1, r"^\| G2 \| canonical \| FAILS", r"\| G2 \| canonical \| (FAILS) \|", "str"),
    ("g10_sparc", TABLE, r"^\| \*\*G10\*\* \|", r"(the SPARC grader passes)", "str"),
    ("g10d_xray", TABLE, r"^\| G10d \| X-ray ellipticals", r"\| (X-ray ellipticals) \(7 systems", "str"),
    ("azt1_word", AZT1, r"^# AZT1 result", r"(form B's a0 is constant; the evolving a0\(z\) is the law's, and no healthy action carries it)", "str"),
    ("k074", K322, r"^\| K074 \|", r"(Milgrom cH/2pi thermal reading) \(A\*Lambda=12pi\^3\) \| ([0-9.]+) \|", "str2"),
    ("k347", K322, r"^\| K347 \|", r"\| (thermal Marongwe-Kauffman a0=cH_L/2pi) \| ([0-9.]+) \|", "str2"),
    ("k489", K322, r"^\| K489 \|", r"\| (Verlinde a_V=cH/6 mapped onto the law) \| ([0-9.]+) \|", "str2"),
    ("k489_word", K322, r"^\| K489 \|", r"(DATA-LEVEL landing but shape test G1 fails 0/16)", "str"),
    ("k559", K322, r"^\| K559 \|", r"\| (Verlinde entropic on H_Lambda) \| ([0-9.]+) \|", "str2"),
    ("sparc_line", GTL1, r"^\| G10a \| canonical", r"against a line of " + NUM, "num"),
    ("sparc_can", GTL1, r"^\| G10a \| canonical", r"\| OD:25 " + NUM + r" \|", "num"),
    ("sparc_alt", GTL1, r"^\| G10a \| alt", r"\| OD:25 " + NUM + r" \|", "num"),
    ("wb_undecided", GTL1, r"wide-binary label is UNDECIDED", r"(The registered Gaia DR4 wide-binary label is UNDECIDED on both footings\.)", "str"),
    ("kfp1_word", KFP1, r"^\*\*CONDITIONAL DERIVATION", r"(CONDITIONAL DERIVATION: kappa = 1/2 follows from premise A; premise A is not derived; kappa = 1/2 stays FITTED\.)", "str"),
    ("kfp1_p1", KFP1, r"^\| P1 \|", r"(a0 is the uniform acceleration that takes a body from rest to c over the vacuum's length L)", "str"),
    ("kfp1_k3_v", KFP1, r"^\| K3 \|", r"= \(sqrt\(5\)/3\) c = " + NUM + " c", "num"),
    ("str1_word", STR1, r"^\*\*Word: NO STERADIAN REASON", r"(NO STERADIAN REASON)", "str"),
    ("kvr1_word", KVR1, r"NO INDEPENDENT RULE GIVES ONE HALF", r"(NO INDEPENDENT RULE GIVES ONE HALF)", "str"),
    ("kdl1_word", KDL1, r"^# KDL1 RESULT", r"(NONE: KAPPA STAYS FITTED)", "str"),
    ("oct1_word", OCT1, r"^# OCT1 RESULT", r"(NONE: KAPPA STAYS FITTED AND G0 STAYS FAILS)", "str"),
    ("hold1_word", HOLD1, r"^# HOLD1 RESULT", r"(NONE: KAPPA STAYS FITTED)", "str"),
    ("hold1_trade_can", HOLD1, r"^\| H1 rule-level", r"kappa = " + NUM + r" / [0-9.]+ v\*/c", "num"),
    ("hold1_trade_alt", HOLD1, r"^\| H1 rule-level", r"kappa = [0-9.]+ / " + NUM + r" v\*/c", "num"),
    ("hold1_s2", HOLD1, r"^\| S2 step 2", r"r >= c\^2/a0 = " + NUM + r" c/H \(both footings\)", "num"),
    ("iso1_rindler", ISO1, r"F2 Rindler horizon at L", r"(F2 Rindler horizon at L)", "str"),
    ("kme1_rindler", KME1, r"^\| F4 \| Rindler", r"(Rindler: the observer whose horizon lies at distance L) \| ([0-9]+) \|", "str2"),
    ("pas_doi", PAS_REC, r"^- DOI 10\.5281/zenodo\.", r"DOI (10\.5281/zenodo\.[0-9]+)", "str"),
    ("pas_title", PAS_META, r"\"title\": \"Premise A Is a Unit", r"\"title\": \"(Premise A Is a Unit[^\"]*)\"", "str"),
    ("khs1_doi", KHS1_REC, r"\"doi\": ", r"\"doi\": \"(10\.5281/zenodo\.[0-9]+)\"", "str"),
    ("khs1_title", KHS1_META, r"\"title\": \"kappa = 1/2 Is Still Fitted", r"\"title\": \"([^\"]*)\"", "str"),
    ("khs1_creator", KHS1_META, r"\"name\": ", r"\"name\": \"([^\"]*)\"", "str"),
    ("khs1_affil", KHS1_META, r"\"affiliation\": ", r"\"affiliation\": \"([^\"]*)\"", "str"),
    ("khs1_upload", KHS1_META, r"\"upload_type\": ", r"\"upload_type\": \"([^\"]*)\"", "str"),
    ("khs1_pubtype", KHS1_META, r"\"publication_type\": ", r"\"publication_type\": \"([^\"]*)\"", "str"),
    ("khs1_license", KHS1_META, r"\"license\": ", r"\"license\": \"([^\"]*)\"", "str"),
    ("june_doi", README, r"^\| 2026-06-12 \| \[10\.5281/zenodo\.20670670\]", r"\[(10\.5281/zenodo\.20670670)\]", "str"),
    ("june_title", README, r"^\| 2026-06-12 \| \[10\.5281/zenodo\.20670670\]", r"\) \| (The .*Option) \| v1 \|", "str"),
    ("k322", K322, r"^\| K322 \|", r"(FREE: family realises 1/2 and 1 alike)", "str"),
]


def show(path, pin=PIN):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True)
    if r.returncode:
        raise SystemExit(f"cannot read {path} at {pin}")
    return r.stdout.decode("utf-8")


def read_facts(pin=PIN, text_of=None):
    text_of = text_of or (lambda p: show(p, pin))
    F, cache = {}, {}
    for fid, path, line_re, grp, kind in READ:
        t = cache.setdefault(path, text_of(path))
        hits = [(i + 1, l) for i, l in enumerate(t.splitlines()) if re.search(line_re, l)]
        if not hits:
            raise KeyError(f"{fid}: no line matches {line_re!r} in {path}")
        ln, line = hits[0]
        m = re.search(grp, line)
        if not m:
            raise KeyError(f"{fid}: group {grp!r} not on {path}:{ln}")
        val = float(m.group(1)) if kind == "num" else (m.group(1) if kind == "str" else [m.group(1), m.group(2)])
        F[fid] = dict(value=val, source=f"{path}:{ln}", pin=pin, excerpt=line.strip()[:240])
    return F


def derive(F):
    """SI arithmetic from the read constants (c, G, Mpc, H0, Omega_L): the same arithmetic as EQN1_reader.py."""
    v = {k: d["value"] for k, d in F.items()}
    c, G = v["c"], v["G"]; H0 = v["H0_m_s_Mpc"] / v["Mpc"]               # H0 = 67400 (m/s)/Mpc = 67.4 km/s/Mpc
    ly = c * 365.25 * 86400.0                               # IAU light-year (Julian year), a definition
    D = {}
    for foot, om in (("can", v["Omega_L"]), ("alt", v["Omega_alt"])):
        rho = 3 * om * H0 ** 2 / (8 * math.pi * G)          # rho_Lambda (canonical) or rho_crit (alt)
        L = c / math.sqrt(G * rho)
        a0 = c ** 2 / (2 * L)
        Lam = 8 * math.pi * G * rho / c ** 2                # Einstein: rho_Lambda = Lambda c^2 / (8 pi G)
        D[f"rho_{foot}"] = rho; D[f"L_{foot}"] = L; D[f"L_{foot}_Gly"] = L / ly / 1e9; D[f"a0_{foot}"] = a0
        D[f"Lambda_{foot}"] = Lam
        D[f"a0_{foot}_halfform"] = 0.5 * c * math.sqrt(G * rho)
        D[f"a0_{foot}_lambdaform"] = c ** 2 * math.sqrt(Lam / (32 * math.pi))
        D[f"L2Lam_{foot}"] = L ** 2 * Lam / (8 * math.pi)   # must be 1
        D[f"H_{foot}"] = math.sqrt(8 * math.pi * G * rho / 3)
        D[f"cH_over_a0_{foot}"] = c * D[f"H_{foot}"] / a0
    D["H0_SI"] = H0; D["ly"] = ly
    D["ratio_alt_can"] = D["a0_alt"] / D["a0_can"]
    D["ratio_dex"] = math.log10(D["ratio_alt_can"])
    D["half_gap_pct"] = (10 ** (D["ratio_dex"] / 2) - 1) * 100
    D["v_over_c_rel"] = math.sqrt(1 - 1 / 1.5 ** 2)          # gamma = 1 + a L / c^2 = 3/2 at a = c^2/(2L)
    D["two_sqrt_8pi_3"] = 2 * math.sqrt(8 * math.pi / 3)
    D["cfg493_can_sig_log"] = math.log10(0.5 / v["cfg493_can"]) / v["cfg493_err_dex"]   # the record's own (log) measure
    D["cfg493_alt_sig_log"] = math.log10(0.5 / v["cfg493_alt"]) / v["cfg493_err_dex"]
    D["milgrom_kappa_alt"] = (c * H0 / (2 * math.pi)) / (c * math.sqrt(G * D["rho_alt"]))   # a0 = c H0 / (2 pi)
    D["milgrom_kappa_can"] = (c * H0 / (2 * math.pi)) / (c * math.sqrt(G * D["rho_can"]))
    D["dS_radii_2L"] = 2 * D["L_can"] / math.sqrt(3 / D["Lambda_can"])                 # 2L in de Sitter radii sqrt(3/Lambda)
    return D


def main():
    F = read_facts()
    D = derive(F)
    out = dict(pin=PIN, read=F, derived=D,
               derived_note="computed in SI by EQN1_sources.derive() from the read facts c, G, Mpc, H0_m_s_Mpc, Omega_L, Omega_alt; ly is the IAU light-year (definition)",
               line="kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    json.dump(out, open(os.path.join(HERE, "EQN1_facts.json"), "w"), indent=1, ensure_ascii=False)
    print(f"EQN1 sources at {PIN[:10]}: {len(F)} read facts, {len(D)} derived")
    for k in ("a0_can", "a0_alt", "L_can", "L_alt", "L_can_Gly", "L_alt_Gly", "rho_can", "rho_alt", "Lambda_can", "Lambda_alt", "ratio_alt_can", "half_gap_pct", "v_over_c_rel", "two_sqrt_8pi_3"):
        print(f"  {k} = {D[k]:.6g}")


if __name__ == "__main__":
    main()
