#!/usr/bin/env python3
"""BHN1 version 2 sources: read every number and record word of the corrected BHN1 note from git at one origin pin.
Copied from ../BHN1_black_hole_note_DRAFT/BHN1_sources.py (version 1, left untouched) and extended with the results
that replace version 1's zero class and cited premise: BHS1 A11, HIL1, FEQ1, BHW1, PNF1, DRV1 A22, and version 1's own
published record.

  nice -n 17 python3 -I -B closure_2026_12_10/BHN1_black_hole_note_v2/BHN1v2_sources.py [PIN]

PIN defaults to the first word of BHN1v2_pin.txt. Pin facts are read as in version 1 (one regular-expression group per
fact; each pattern must match exactly as often as stated; a JSON path; a count of matching lines; the last commit that
touched a file at the pin). Kit facts (prefix k_) are read from this kit's own Lean rebuild outputs
(BHN1v2_lean_build.out, BHN1v2_lean_axioms.out, BHN1v2_lean_twins.out), which are made by BHN1v2_lean_build.py from
the pin's sources and are not themselves at the pin. Writes BHN1v2_facts.json. Reads no network.
Carl's decision (2026-12-11). kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing;
changes no gate word."""
import json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

C = "closure_2026_12_10/"; E = "closure_2026_12_11/"
B = C + "BHS1_black_hole_solution/"
R0 = B + "RESULT.md"; R5 = B + "RESULT_A5.md"; R6 = B + "RESULT_A6.md"; R7 = B + "RESULT_A7.md"; R8 = B + "RESULT_A8.md"
R10 = B + "RESULT_A10.md"; R11 = B + "RESULT_A11.md"; F11 = B + "FROZEN_CRITERIA_A11.md"
F8 = B + "FROZEN_CRITERIA_A8.md"; DEP = B + "DEPARTURES.md"
AXO = B + "bhs1_axioms.out"; AX11 = B + "bhs1_a11_axioms.out"; MU11 = B + "bhs1_a11_mutate_lean.out"
RES = C + "DRV1_derivation_spine/RESULT.md"; F19 = C + "DRV1_derivation_spine/FROZEN_CRITERIA_A19.md"
F22 = C + "DRV1_derivation_spine/FROZEN_CRITERIA_A22.md"
DEC = C + "CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"
CS = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
FCR = C + "FCN1_full_chain_note_DRAFT/FCN1_record.json"
V1 = C + "BHN1_black_hole_note_DRAFT/"; V1R = V1 + "BHN1_record.json"; V1P = V1 + "BHN1_pin.txt"; V1T = V1 + "BHN1_black_hole_note_2026.tex"
HIL = E + "HIL1_hilbert_variation/"; FEQ = E + "FEQ1_field_equations/"; BHW = E + "BHW1_hole_wide_chart/"
PNF = E + "PNF1_published_note_fidelity/"
LEAN = "fable_independent_2026/lean_2026/"
STA = LEAN + "BHS1/Stationary.lean"; TOOL = LEAN + "lean-toolchain"; MANI = LEAN + "lake-manifest.json"
META = "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json"

A19 = r"\*\*Addendum A19 \(Carl's decision 2026-12-11; criteria FROZEN_CRITERIA_A19\.md, origin [0-9a-f]{10}\): SPINE CLOSED: NO\. SPINE COMPLETE: NO\.\*\*"
A22 = r"\*\*Addendum A22 \(Carl's decision 2026-12-11; criteria FROZEN_CRITERIA_A22\.md, origin [0-9a-f]{10}\): SPINE CLOSED: NO\. SPINE COMPLETE: NO\.\*\*"

# (key, path, pattern, matches wanted)
RX = [
    # BHS1 base result
    ("bh_exact", R0, r"Form B's black hole is \*\*(Schwarzschild-de Sitter exactly)\*\*, with the clock running", 1),
    ("bh_5c", R0, r"^\| 5c\. (strong-field perturbations \(curvature couplings, quasinormal modes\)) \| not computed \| \*\*OPEN\*\* \|$", 1),
    ("bh_4d", R0, r"^\| 4d\. (join of falling clock \(hole\) and held clock \(law zone\)) \| [^|]*\| \*\*OPEN\*\* \|$", 1),
    ("bh_law", R0, r"^(The law does not show on this clock)\. The law needs a held", 1),
    # A5, A6, A7, A8 (record words; version 1's history)
    ("w_a5", R5, r"^\*\*(S18: PROVED MODULO CovariantELForm)\.\*\*$", 1),
    ("a5_dom", R5, r"\*\*G_bc \+ Lam g_bc = 0, all 16 components\*\* \(sds_einstein\), (wherever r > 0, 0 < f\(r\) < 1 and sin theta != 0);", 1),
    ("a5_no_palais", R5, r"^- (No symmetry reduction, no reduced Lagrangian, no Palais)\.", 1),
    ("w_a6", R6, r"^\*\*(S18: PROVED MODULO HILBERT \(literature\))\.\*\*$", 1),
    ("a6_novc", R6, r"^- Every variation is a Mathlib HasDerivAt along a slot line of Ldens\. (No variational calculus is assumed)\.", 1),
    ("w_a7", R7, r"^\*\*(S18: PROVED MODULO HILBERT \(cited, D41 proved\))\.\*\*$", 1),
    ("w_a8", R8, r"^\*\*(LOCATOR EXACT)\.\*\*$", 1),
    ("cr_arxiv", R8, r"^Sean M\. Carroll, \"Lecture Notes on General Relativity\", arXiv:(gr-qc/9712019v1) \(", 1),
    ("cr_date", R8, r"arXiv:gr-qc/9712019v1 \((3 Dec 1997, only version)\), chapter", 1),
    ("cr_chap", R8, r"only version\), (chapter 4 \"Gravitation\"), printed pp\.", 1),
    ("cr_pages", R8, r"chapter 4 \"Gravitation\", printed pp\. (\d+-\d+)\. The equations used are:", 1),
    ("eq_sh", R8, r"^- \((4\.54)\)-\(4\.55\): S_H = int d\^n x sqrt\(-g\) R\.$", 1),
    ("eq_sh2", R8, r"^- \(4\.54\)-\((4\.55)\): S_H = int d\^n x sqrt\(-g\) R\.$", 1),
    ("eq_split", R8, r"^- \((4\.56)\): delta S = \(dS\)_1 \+ \(dS\)_2 \+ \(dS\)_3\.$", 1),
    ("eq_riem", R8, r"^- \((4\.60)\): delta R\^r_mln = ", 1),
    ("eq_stokes", R8, r"^- \((4\.61)\): \(dS\)_1 is a total covariant divergence, zero by Stokes\.$", 1),
    ("eq_detg", R8, r"^- \((4\.65)\): delta sqrt\(-g\) = -\(1/2\) sqrt\(-g\) g_mn delta g\^mn\.$", 1),
    ("eq_hilb", R8, r"^- \((4\.66)\): delta S = int d\^n x sqrt\(-g\)\(R_mn - \(1/2\) R g_mn\) delta g\^mn\.$", 1),
    ("eq_fd", R8, r"^- \((4\.67)\): the functional-derivative form\.$", 1),
    ("eq_typo", R8, r"^The printed \((4\.57)\) carries an index typo and is not used\.", 1),
    ("hilb_ref", R8, r"The original is Hilbert, (Nachr\. Ges\. Wiss\. Goettingen, Math\.-Phys\. Kl\. \(1915\) 395-407)\.$", 1),
    ("a8_lam", R8, r"\| Lambda \| not in \(4\.54\)-\(4\.66\) \|[^|]*\| (added through a Lean lemma) \|$", 1),
    ("a8_norm", R8, r"\| normalisation \|[^|]*\|[^|]*\| (both sides times 1/\(4K\)) \|$", 1),
    ("a8_sign", R8, r"(That is de Sitter with Lam > 0), so", 1),
    ("d52", DEP, r"^  - (The equation content of Carroll gr-qc/9712019v1 \(4\.54\)-\(4\.67\) is taken from the coordinating session's reading of the PDF)\.", 1),
    ("d52_fetch", DEP, r"reading of the PDF\. (This lane fetched nothing and commits no PDF)\.", 1),
    # A10: the clock at the bifurcation sphere
    ("w_a10", R10, r"^## Word: \*\*(PG CLOCK: BLACK-HOLE BRANCH ONLY) \(no-go proved\);", 1),
    # A11: the class of version 1 and its repair
    ("w_a11a", R11, r"^\*\*(VACUOUS, REPAIRED) — S18 results HOLD\.\*\*", 1),
    ("w_a11b", R11, r"^\*\*VACUOUS, REPAIRED — (S18 results HOLD)\.\*\*", 1),
    ("a11_lines", R11, r"Diff audit \(bhs1_a11_diff\.py -> \.out, \.json\): (\d+) changed lines across the three copies", 1),
    # HIL1, FEQ1, BHW1: the words
    ("w_hil", HIL + "VERDICT.md", r"^\*\*(HILBERT'S VARIATION PROVED ON THE CHART; STATIONARITY WITHOUT A CITED PREMISE; CERTIFICATE PREMISE DERIVED)\.\*\*$", 1),
    ("hil_v", HIL + "VERDICT.md", r"^Fact line of block V: \*\*(BHS1 A7's variation class is the zero variation)\.\*\*$", 1),
    ("hil_ax", HIL + "hil1_axioms.out", r"^# #print lines: (\d+); axiom lines: \d+; standard", 1),
    ("hil_std", HIL + "hil1_axioms.out", r"^# #print lines: \d+; axiom lines: \d+; standard \[propext, Classical\.choice, Quot\.sound\]: (\d+);", 1),
    ("w_feq", FEQ + "VERDICT.md", r"^\*\*(FIELD EQUATIONS OF THE P = 0 SECTOR DERIVED ON THE CHART ; HOLE REPRODUCED) ;", 1),
    ("w_bhw", BHW + "VERDICT.md", r"^\*\*(STATIONARY ON THE WIDE CHART \(THROUGH THE HORIZON\) ; VALUE NON-ZERO OFF THE SOLUTION)\.\*\*$", 1),
    ("bhw_ax", BHW + "bhw1_axioms.out", r"^AUDIT BHW1: theorems (\d+), non-standard 0$", 1),
    # PNF1: the reading of version 1 against its Lean
    ("pnf_word", PNF + "VERDICT.md", r"^\*\*(MISMATCHES FOUND: \d+)\*\* entries beyond the controls", 1),
    ("pnf_n", PNF + "VERDICT.md", r"^\| BHN1 \| (\d+) \| \d+ \| \d+ \(\d\) \| \d+ \| \d+ \| \d+ \|$", 1),
    ("pnf_str", PNF + "VERDICT.md", r"^\| BHN1 \| \d+ \| \d+ \| (\d+) \(\d\) \| \d+ \| \d+ \| \d+ \|$", 1),
    # DRV1: A19 (the grade version 1 printed) and A22 (the spine at the pin)
    ("drv_counts", RES, A19 + r" No count or word changes \(([^)]*)\)\.", 1),
    ("drv_r1", RES, r"^- \*\*S18 \(BHS1 A8\): (OPEN under A9)\*\* \(cited theorem as hypothesis; no domain-restricted PROVED in A9\)\.$", 1),
    ("drv_r2", RES, r"^- \*\*Reading 2: (S18-chart PROVED MODULO NAMED CLASSICAL THEOREM)\*\* \(Carroll gr-qc/9712019 eq\. \(4\.66\); Hilbert 1915\), outside the counts\.$", 1),
    ("drv22_word", RES, A22.replace(r"SPINE CLOSED: NO\. SPINE COMPLETE: NO\.", r"(SPINE CLOSED: NO\. SPINE COMPLETE: NO\.)"), 1),
    ("drv22_flag", RES, r"^- S18: GCW1 recorded as information\. (Flag \(not graded\): HIL1's criteria disclose that BHS1 A7's VarOK may be the zero class, which would make S18-chart's integrated statements vacuous \(A22-D4\))\.$", 1),
    ("s_rows", RES, r"A9's words, not moved; (\d+) rows: \d+ PROVED,", 1),
    ("s_proved", RES, r"A9's words, not moved; \d+ rows: (\d+) PROVED, \d+ PROVED-DISCRETE", 1),
    ("s_disc", RES, r"A9's words, not moved; \d+ rows: \d+ PROVED, (\d+) PROVED-DISCRETE, \d+ COMPLETE-WITH-NUMERICS", 1),
    ("s_cwn", RES, r"\d+ PROVED-DISCRETE, (\d+) COMPLETE-WITH-NUMERICS, \d+ POSTULATE \(P14, P16\), \d+ FITTED \(L\*\), \d+ OPEN \(S2b, S12d, S14b\); new row", 1),
    ("s_post", RES, r"\d+ COMPLETE-WITH-NUMERICS, (\d+) POSTULATE \(P14, P16\), \d+ FITTED \(L\*\), \d+ OPEN \(S2b, S12d, S14b\); new row", 1),
    ("s_fit", RES, r"\d+ POSTULATE \(P14, P16\), (\d+) FITTED \(L\*\), \d+ OPEN \(S2b, S12d, S14b\); new row", 1),
    ("s_open", RES, r"\d+ FITTED \(L\*\), (\d+) OPEN \(S2b, S12d, S14b\); new row S18", 1),
    ("s_open_names", RES, r"\d+ FITTED \(L\*\), \d+ OPEN \((S2b, S12d, S14b)\); new row S18", 1),
    # the gate record (Carl's decision 2026-12-10) and the footings
    ("t_pass", DEC, r"form B (\d+) PASSES / \d+ FAILS \(G2, G10c, G11a, G13a\)", 1),
    ("t_fail", DEC, r"form B \d+ PASSES / (\d+) FAILS \(G2, G10c, G11a, G13a\)", 1),
    ("t_fails", DEC, r"form B \d+ PASSES / \d+ FAILS \((G2, G10c, G11a, G13a)\)", 1),
    ("t_nd", DEC, r"FAILS \(G2, G10c, G11a, G13a\) / (\d+) NOT DECIDED \(G15, G16\) / \d+ NO-GO \(G0b\)", 1),
    ("t_nd_names", DEC, r"FAILS \(G2, G10c, G11a, G13a\) / \d+ NOT DECIDED \((G15, G16)\) / \d+ NO-GO \(G0b\)", 1),
    ("t_nogo", DEC, r"NOT DECIDED \(G15, G16\) / (\d+) NO-GO \(G0b\)", 1),
    ("t_letter", DEC, r"On the letter, printed beside: (\d+ / \d+ / \d+), unchanged\.", 1),
    ("a0_can", CS, r"Canonical a0 (\d\.\d+e-11)", 1),
    ("a0_alt", CS, r"alt a0 (\d\.\d+e-10) m s\^-2 are never pooled", 1),
    ("kappa", CS, r"kappa = (\d/\d) and \d\.\d+ are FITTED", 1),
    ("share", CS, r"kappa = \d/\d and (\d\.\d+) are FITTED", 1),
    # version 1: its pin and its title
    ("v1_pin", V1P, r"^([0-9a-f]{10}) origin/main when the kit was pinned", 1),
    ("v1_title", V1T, r"^\\title\{(A Machine-Checked Stealth Schwarzschild-de Sitter Solution of a Khronon-Flux Action, Modulo the Hilbert Variation)\}$", 1),
]
JS = [("mathlib_rev", MANI, ["packages", 0, "rev"]), ("fcn_doi", FCR, ["doi"]), ("v1_doi", V1R, ["doi"]),
      ("v1_concept", V1R, ["conceptdoi"])]
COUNTS = [  # (key, path, line pattern): number of matching lines
    ("n11_std", AX11, r"^'.+' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$"),
    ("n11_lines", AX11, r"^'.+' (depends on axioms|does not depend on any axioms)"),
    ("n11_sorry", AX11, r"sorryAx"),
    ("n11_mut_err", MU11, r"^BHS1_A11_MUTATE\.lean:\d+:\d+: error"),
    ("bhw_ax_lines", BHW + "bhw1_axioms.out", r"^BHW1\.\S+ : \[propext, Classical\.choice, Quot\.sound\]$"),
]
COMMITS = [("c_a5", R5), ("c_a6", R6), ("c_a7", R7), ("c_a8", R8), ("c_a10", R10), ("c_a11", R11), ("c_a11c", F11),
           ("c_hil", HIL + "VERDICT.md"), ("c_hilc", HIL + "FROZEN_CRITERIA.md"), ("c_feq", FEQ + "VERDICT.md"),
           ("c_bhw", BHW + "VERDICT.md"), ("c_bhwc", BHW + "FROZEN_CRITERIA.md"), ("c_pnf", PNF + "VERDICT.md"),
           ("c_drv", RES), ("c_drvc", F19), ("c_drv22c", F22), ("c_v1kit", V1T), ("c_dec", DEC), ("c_sta", STA)]
# kit facts: this kit's Lean rebuild at the pin (files in this folder, made by BHN1v2_lean_build.py)
KB = "BHN1v2_lean_build.out"; KA = "BHN1v2_lean_axioms.out"; KT = "BHN1v2_lean_twins.out"
KRX = [
    ("k_pin", KB, r"^# pin: ([0-9a-f]{10})$", 1),
    ("k_mods", KB, r"^# modules in the import closure of BHN1v2_Cited: (\d+);", 1),
    ("k_cited", KB, r"^BHN1v2_Cited exit 0 \d+s; cited (\d+); axiom lines", 1),
    ("k_std", KB, r"^BHN1v2_Cited exit 0 \d+s; cited \d+; axiom lines \d+: standard (\d+), none \d+, other 0; sorryAx 0; errors 0$", 1),
    ("k_none", KB, r"^BHN1v2_Cited exit 0 \d+s; cited \d+; axiom lines \d+: standard \d+, none (\d+), other 0; sorryAx 0; errors 0$", 1),
    ("k_twins", KB, r"^# twins failing as required: (\d+/\d+); controls", 1),
    ("k_ctrls", KB, r"; controls compiling as required: (\d+/\d+)$", 1),
    ("k_ok", KB, r"^(BHN1v2 LEAN BUILD OK)$", 1),
]
KCOUNTS = [("k_modok", KB, r"^\S+ exit 0 \d+s errors 0 sorry-warnings 0 source ")]


def git(*a):
    return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True)


def show(pin, path):
    r = git("show", f"{pin}:{path}")
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def clean(s):
    return re.sub(r"\s+", " ", s.replace("**", "").replace("`", "")).strip()


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "BHN1v2_pin.txt")).read().split()[0]
    F = {}; cache = {}
    def text(p):
        if p not in cache: cache[p] = show(pin, p).replace("`", "")
        return cache[p]
    def put(k, v, src, how):
        if k in F: sys.exit(f"duplicate fact {k}")
        F[k] = {"value": v, "source": src, "read": how}
    def rx_all(table, get, where):
        for k, path, rx, n in table:
            rx = rx.replace(" ", r"\s+")
            ms = list(re.finditer(rx, get(path), re.M))
            if len(ms) != n: sys.exit(f"fact {k}: {len(ms)} matches of {rx!r} in {path} {where} (want {n})")
            put(k, clean(ms[0].group(1)), path, ["regex", rx, where])
    rx_all(RX, text, f"at {pin}")
    for k, path, jp in JS:
        v = json.loads(show(pin, path))
        for p in jp: v = v[p]
        put(k, v, path, ["json"] + jp)
    if json.loads(text(MANI))["packages"][0]["name"] != "mathlib": sys.exit("lake-manifest: package 0 is not mathlib")
    put("lean_tc", text(TOOL).strip().split(":")[-1], TOOL, ["file", "text after the last colon"])
    for k, path, rx in COUNTS:
        put(k, str(len(re.findall(rx, text(path), re.M))), path, ["count of lines", rx])
    for k, path in COMMITS:
        h = git("log", "-1", "--format=%H", pin, "--", path).stdout.strip()
        if not re.fullmatch(r"[0-9a-f]{40}", h): sys.exit(f"no commit for {path} at {pin}")
        put(k, h[:10], path, ["git log -1 at the pin", path])
    meta = json.loads(show(pin, META))
    put("creator", meta["metadata"]["creators"][0]["name"], META, ["json", "metadata", "creators", 0, "name"])
    put("affil", meta["metadata"]["creators"][0]["affiliation"], META, ["json", "metadata", "creators", 0, "affiliation"])
    kit = lambda p: open(os.path.join(HERE, p), encoding="utf-8").read()
    rx_all(KRX, kit, "(kit file)")
    for k, path, rx in KCOUNTS:
        put(k, str(len(re.findall(rx, kit(path), re.M))), path, ["count of lines", rx, "(kit file)"])
    if F["k_pin"]["value"] != pin: sys.exit("the kit's Lean rebuild was not made at this pin")
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "BHN1v2_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"{len(F)} facts read at {pin}")


if __name__ == "__main__":
    main()
