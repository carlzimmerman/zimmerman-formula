#!/usr/bin/env python3
"""BHN2 sources: read every number and record word of the BHN2 note (version 2 of the BHN1 note: the stealth
Schwarzschild-de Sitter hole of action (A), machine-checked; lane BHS1 addenda A5 to A8 and A11, lanes HIL1, NVA1,
FEQ1 and BHW1, the PNF1 fidelity check, DRV1 addenda A19 to A22) from git at one origin pin. Adapted from
BHN1_sources.py (version 1's kit), whose facts are all kept; the version-1 receipt is read for the new-version metadata.

  nice -n 17 python3 -I -B closure_2026_12_11/BHN2_black_hole_note_v2/BHN2_sources.py [PIN]

PIN defaults to the first word of BHN2_pin.txt. Each fact is read by script from a committed file at the pin: one
regular-expression group for Markdown and text files (backticks removed before matching, whitespace collapsed and
Markdown bold removed in the value; each pattern must match exactly as often as stated; each space in a pattern
matches any run of whitespace); a JSON path for JSON files; a count of matching lines for the Lean outputs; or the
last commit that touched a file at the pin (10 hex digits). Author and affiliation come from CLN1's committed Zenodo
metadata, as in the SPN1 and FCN1 kits. Writes BHN2_facts.json. Reads no network.
kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word."""
import json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

C = "closure_2026_12_10/"
B = C + "BHS1_black_hole_solution/"
R0 = B + "RESULT.md"; R5 = B + "RESULT_A5.md"; R6 = B + "RESULT_A6.md"; R7 = B + "RESULT_A7.md"; R8 = B + "RESULT_A8.md"
F8 = B + "FROZEN_CRITERIA_A8.md"; DEP = B + "DEPARTURES.md"; PAT = B + "BHS1_A8_S18_PATCH.md"
AXO = B + "bhs1_axioms.out"; MUO = B + "bhs1_a8_mutate_lean.out"; BLD = B + "bhs1_a8_build.out"
RES = C + "DRV1_derivation_spine/RESULT.md"; F19 = C + "DRV1_derivation_spine/FROZEN_CRITERIA_A19.md"
DEC = C + "CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"
CS = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
FCR = C + "FCN1_full_chain_note_DRAFT/FCN1_record.json"
LEAN = "fable_independent_2026/lean_2026/"
STA = LEAN + "BHS1/Stationary.lean"; VAR = LEAN + "BHS1/Variations.lean"; COV = LEAN + "BHS1/Covariant.lean"
TOOL = LEAN + "lean-toolchain"; MANI = LEAN + "lake-manifest.json"
META = "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json"
# added for version 2
V1R = C + "BHN1_black_hole_note_DRAFT/BHN1_record.json"            # version 1's Zenodo receipt
D11 = "closure_2026_12_11/"
HIL = D11 + "HIL1_hilbert_variation/"; FEQ = D11 + "FEQ1_field_equations/"; BHW = D11 + "BHW1_hole_wide_chart/"
NVA = D11 + "NVA1_nonvacuity_audit/"; PNF = D11 + "PNF1_published_note_fidelity/"
R11 = B + "RESULT_A11.md"; A11AX = B + "bhs1_a11_axioms.out"
SPN = C + "DRV1_derivation_spine/SPINE.md"

A19 = r"\*\*Addendum A19 \(Carl's decision 2026-12-11; criteria FROZEN_CRITERIA_A19\.md, origin [0-9a-f]{10}\): SPINE CLOSED: NO\. SPINE COMPLETE: NO\.\*\*"

# (key, path, pattern, matches wanted)
RX = [
    # BHS1 base result: what the hole is, and what stays open
    ("bh_exact", R0, r"Form B's black hole is \*\*(Schwarzschild-de Sitter exactly)\*\*, with the clock running", 1),
    ("bh_5c", R0, r"^\| 5c\. (strong-field perturbations \(curvature couplings, quasinormal modes\)) \| not computed \| \*\*OPEN\*\* \|$", 1),
    ("bh_4d", R0, r"^\| 4d\. (join of falling clock \(hole\) and held clock \(law zone\)) \| [^|]*\| \*\*OPEN\*\* \|$", 1),
    ("bh_law", R0, r"^(The law does not show on this clock)\. The law needs a held", 1),
    # A5: the explicit geometry and the covariant equations
    ("w_a5", R5, r"^\*\*(S18: PROVED MODULO CovariantELForm)\.\*\*$", 1),
    ("a5_dom", R5, r"\*\*G_bc \+ Lam g_bc = 0, all 16 components\*\* \(sds_einstein\), (wherever r > 0, 0 < f\(r\) < 1 and sin theta != 0);", 1),
    ("a5_no_palais", R5, r"^- (No symmetry reduction, no reduced Lagrangian, no Palais)\.", 1),
    # A6: the matter variations
    ("w_a6", R6, r"^\*\*(S18: PROVED MODULO HILBERT \(literature\))\.\*\*$", 1),
    ("a6_novc", R6, r"^- Every variation is a Mathlib HasDerivAt along a slot line of Ldens\. (No variational calculus is assumed)\.", 1),
    # A7: D41 proved
    ("w_a7", R7, r"^\*\*(S18: PROVED MODULO HILBERT \(cited, D41 proved\))\.\*\*$", 1),
    ("a7_guess", R7, r"^(The frozen guess was MODULO ONE CITED STATEMENT; that guess failed)\.", 1),
    # A8: the locator and the comparison
    ("w_a8", R8, r"^\*\*(LOCATOR EXACT)\.\*\*$", 1),
    ("a8_s18", R8, r"Word proposed for S18: \*\*(PROVED MODULO HILBERT \(cited by equation: Carroll gr-qc/9712019 \(4\.66\); D41 proved\))\.\*\*", 1),
    ("a8_ext", R8, r"^- (One extension had to be removed)\. The A7 premise also covered non-symmetric delta G\^mn\.", 1),
    ("a8_guess", R8, r"The (frozen guess \(EXACT after a symmetry hypothesis\) held)\.", 1),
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
    ("a8_var", R8, r"\| variations \| \"vanish at infinity\" for \(4\.61\) \| [^|]*\| (subclass \(premise weaker\)) \|$", 1),
    ("a8_ident", R8, r"\| meaning of delta S \|[^|]*\|[^|]*\| (this identification is the cited content) \|$", 1),
    ("a8_lam", R8, r"\| Lambda \| not in \(4\.54\)-\(4\.66\) \|[^|]*\| (added through a Lean lemma) \|$", 1),
    ("a8_norm", R8, r"\| normalisation \|[^|]*\|[^|]*\| (both sides times 1/\(4K\)) \|$", 1),
    ("a8_sign", R8, r"(That is de Sitter with Lam > 0), so", 1),
    ("a8_nothing", R8, r"^(Nothing in the premise is outside \(4\.56\)-\(4\.67\) together with Lean's own \(4\.65\))\.$", 1),
    ("a8_matter", R8, r"^- (The matter theorems \(a\)-\(d\) are unchanged; they hold for any delta G, symmetric or not)\.$", 1),
    ("d52", DEP, r"^  - (The equation content of Carroll gr-qc/9712019v1 \(4\.54\)-\(4\.67\) is taken from the coordinating session's reading of the PDF)\.", 1),
    ("d52_fetch", DEP, r"reading of the PDF\. (This lane fetched nothing and commits no PDF)\.", 1),
    ("d52_ch3", DEP, r"(Carroll's chapter-3 definition equations were not read, so no chapter-3 equation number is quoted)\.", 1),
    # DRV1 A19: the grading, both readings, word for word; the counts
    ("drv_word", RES, A19.replace(r"SPINE CLOSED: NO\. SPINE COMPLETE: NO\.", r"(SPINE CLOSED: NO\. SPINE COMPLETE: NO\.)"), 1),
    ("drv_counts", RES, A19 + r" No count or word changes \(([^)]*)\)\.", 1),
    ("drv_r1", RES, r"^- \*\*S18 \(BHS1 A8\): (OPEN under A9)\*\* \(cited theorem as hypothesis; no domain-restricted PROVED in A9\)\.$", 1),
    ("drv_r1_why", RES, r"^- \*\*S18 \(BHS1 A8\): OPEN under A9\*\* \((cited theorem as hypothesis; no domain-restricted PROVED in A9)\)\.$", 1),
    ("drv_r2", RES, r"^- \*\*Reading 2: (S18-chart PROVED MODULO NAMED CLASSICAL THEOREM)\*\* \(Carroll gr-qc/9712019 eq\. \(4\.66\); Hilbert 1915\), outside the counts\.$", 1),
    ("drv_r2_loc", RES, r"^- \*\*Reading 2: S18-chart PROVED MODULO NAMED CLASSICAL THEOREM\*\* \((Carroll gr-qc/9712019 eq\. \(4\.66\); Hilbert 1915)\), outside the counts\.$", 1),
    ("drv_cond", RES, r"^  - (Both of A18's conditions are met)\. The premise is HilbertIntegrated alone", 1),
    ("drv_scope", RES, r"^  - Scope: (\(A\)'s action is stationary on the chart domain between the horizons, off the axis, for every gamma_L, Lambda, M, mu_K)\.", 1),
    ("drv_hor", RES, r"for every gamma_L, Lambda, M, mu_K\. (The horizon and the interior are not certified)\.$", 1),
    ("drv_check", RES, A19 + r" No count or word changes \([^)]*\)\. Check: (\d+/\d+ standard axioms, \d+ sorry)", 1),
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
    # the Lean outputs
    ("mut_exit", MUO, r"^exit (\d+)$", 1),
    ("bld_exit", BLD, r"^exit (\d+)$", 1),
    ("bld_ok", BLD, r"^(Build completed successfully) \(\d+ jobs\)\.$", 1),
    # ---- version 2: the lanes that landed after version 1 (their own words) ----
    # HIL1: Hilbert's variation on the chart; the published class was the zero variation
    ("hil_word", HIL + "VERDICT.md", r"^\*\*(HILBERT'S VARIATION PROVED ON THE CHART; STATIONARITY WITHOUT A CITED PREMISE; CERTIFICATE PREMISE DERIVED)\.\*\*$", 1),
    ("hil_factv", HIL + "VERDICT.md", r"^Fact line of block V: \*\*(BHS1 A7's variation class is the zero variation)\.\*\*$", 1),
    ("hil_rec", HIL + "VERDICT.md", r"^- Record chain: (\d+) modules, all exit 0\. Lane: \d+ modules, all exit 0, 0 errors", 1),
    ("hil_lane", HIL + "VERDICT.md", r"^- Record chain: \d+ modules, all exit 0\. Lane: (\d+) modules, all exit 0, 0 errors", 1),
    ("hil_ax", HIL + "VERDICT.md", r"^- HIL1_Axioms\.lean: (\d+) declarations, \d+ on \[propext, Classical\.choice, Quot\.sound\], no sorryAx", 1),
    ("hil_twins", HIL + "VERDICT.md", r"^- Twins: (\d+ of \d+) fail to compile as required", 1),
    ("hil_lim", HIL + "VERDICT.md", r"^- (A chart statement: fixed coordinates on an open set of R\^4, dimension 4, the inverse metric as the varied field, symmetric variations, smooth with compact support inside the chart)\.", 1),
    ("hil_lim2", HIL + "VERDICT.md", r"inside the chart\. (No atlas, no boundary term, no statement about the value of the action; dS is a difference)\.$", 1),
    ("hil_exit", HIL + "VERDICT.md", r"^- Record chain: \d+ modules, all exit (\d+)\. Lane: \d+ modules, all exit \1, 0 errors", 1),
    ("feq_exit", FEQ + "VERDICT.md", r"^- \d+ record modules of the import closure and the lane's \d+ modules, each compiled from source, one Lean process at a time: every one exit (\d+) \(feq1_build\.out\)", 1),
    ("bhw_exit", BHW + "VERDICT.md", r"^- \d+ record modules of the import closure \(the record chain, HIL1, FEQ1\) and the lane's module, each compiled from source, one Lean process at a time: every one exit (\d+) \(bhw1_build\.out\)", 1),
    # FEQ1: the field equations of the P = 0 sector from the action; the hole through the general formula
    ("feq_word", FEQ + "VERDICT.md", r"^\*\*(FIELD EQUATIONS OF THE P = 0 SECTOR DERIVED ON THE CHART ; HOLE REPRODUCED ; FRW EQUATIONS DERIVED ; PREMISE LINK PROVED)\.\*\*$", 1),
    ("feq_rec", FEQ + "VERDICT.md", r"^- (\d+) record modules of the import closure and the lane's \d+ modules, each compiled from source", 1),
    ("feq_lane", FEQ + "VERDICT.md", r"^- \d+ record modules of the import closure and the lane's (\d+) modules, each compiled from source", 1),
    ("feq_twins", FEQ + "VERDICT.md", r"^- Twins T1 to T4 as frozen: (\d+ of \d+) fail to compile", 1),
    ("feq_ctrl", FEQ + "VERDICT.md", r"control \(the same file with the mutation undone, twins/controls/\) compiles: (\d+ of \d+)\.", 1),
    ("feq_ax_thm", FEQ + "feq1_axioms.out", r"^AUDIT FEQ1: theorems (\d+), non-standard \d+$", 1),
    ("feq_ax_ns", FEQ + "feq1_axioms.out", r"^AUDIT FEQ1: theorems \d+, non-standard (\d+)$", 1),
    # BHW1: the hole on the wide chart, through the horizon
    ("bhw_word", BHW + "VERDICT.md", r"^\*\*(STATIONARY ON THE WIDE CHART \(THROUGH THE HORIZON\) ; VALUE NON-ZERO OFF THE SOLUTION)\.\*\*$", 1),
    ("bhw_rec", BHW + "VERDICT.md", r"^- (\d+) record modules of the import closure \(the record chain, HIL1, FEQ1\) and the lane's module", 1),
    ("bhw_twins", BHW + "VERDICT.md", r"each with a control: (\d+ of \d+) twins fail to compile and \d+ of \d+ controls compile", 1),
    ("bhw_ctrl", BHW + "VERDICT.md", r"each with a control: \d+ of \d+ twins fail to compile and (\d+ of \d+) controls compile", 1),
    ("bhw_lim", BHW + "VERDICT.md", r"^- (One chart, off the axis, r > 0)\. Nothing at r = 0", 1),
    ("bhw_lim2", BHW + "VERDICT.md", r"^- One chart, off the axis, r > 0\. (Nothing at r = 0, on the axis, or about the bifurcation sphere \(not in this chart\))\.", 1),
    ("bhw_ax_thm", BHW + "bhw1_axioms.out", r"^AUDIT BHW1: theorems (\d+), non-standard \d+$", 1),
    ("bhw_ax_ns", BHW + "bhw1_axioms.out", r"^AUDIT BHW1: theorems \d+, non-standard (\d+)$", 1),
    # NVA1: the copy of the class on the wide domain
    ("nva_word", NVA + "VERDICT.md", r"^\*\*(FURTHER DEFECTS FOUND: \d+)\*\* \(", 1),
    ("nva_h", NVA + "VERDICT.md", r"^3\. BHS1H\.A7\.VarOK \(found by the whole-record scan; not cited by name in the spine\): the copy of BHS1 A7's class in BHS1/H/Stationary\.lean\. (Its 22 theorems and BHS1H\.A9\.stationary_on_wide_domain hold only for the zero variation)\.$", 1),
    # BHS1 A11: the class repaired in copies
    ("a11_word", R11, r"^\*\*(VACUOUS, REPAIRED \u2014 S18 results HOLD)\.\*\*", 1),
    ("a11_mods", R11, r"lake build BHS1\.R\.Witness exits 0 and builds (\d+) modules", 1),
    ("a11_ax", R11, r"^- Axioms \(BHS1_A11_Axioms\.lean -> bhs1_a11_axioms\.out\): (\d+ of \d+) on \[propext, Classical\.choice, Quot\.sound\]\.", 1),
    ("a11_mut", R11, r"^- MUTATE \(BHS1_A11_MUTATE\.lean -> bhs1_a11_mutate_lean\.out\), exit (\d+):$", 1),
    # PNF1: the fidelity check of version 1 (its word for this note is in the verdict's headline)
    ("pnf_bhn", PNF + "VERDICT.md", r"^## (BHN1, the black-hole note) \(DOI 10\.5281/zenodo\.\d+\)$", 1),
    # DRV1 at this pin: A20-A22 (the spine's words; S18 not regraded since A21)
    ("drv22_word", RES, r"^\*\*Addendum A22 \(Carl's decision 2026-12-11; criteria FROZEN_CRITERIA_A22\.md, origin [0-9a-f]{10}\): (SPINE CLOSED: NO\. SPINE COMPLETE: NO\.)\*\*", 1),
    ("drv22_counts", RES, r"are applied\. No count or word changes: (\d+ PROVED / \d+ PROVED-DISCRETE / \d+ COMPLETE-WITH-NUMERICS / \d+ POSTULATE \(P14, P16\) / \d+ FITTED / \d+ OPEN \(S2b, S12d, S14b\), plus S18 OPEN)\.", 1),
    ("drv20_s18", RES, r"^- \*\*S18 \(BHS1 A9\): (OPEN under A9)\.\*\*$", 1),
    ("drv20_r2", RES, r"^ - Reading 2: (S18-chart PROVED MODULO NAMED CLASSICAL THEOREM \(Carroll \(4\.66\); Hilbert 1915\), now on \{r > 0, f < 1\} off the axis, per fixed s)\.", 1),
    ("drv20_nc", RES, r"^ - Not certified: (r = 0, the axis, the f = 1 level, the bifurcation sphere and second exterior, the glued extension)\.$", 1),
    ("drv21_s18", RES, r"^- \*\*S18 \(BHS1 A10\): (OPEN)\.\*\* S18-chart keeps A20's reading-2 word\.$", 1),
    ("drv21_keep", RES, r"^- \*\*S18 \(BHS1 A10\): OPEN\.\*\* (S18-chart keeps A20's reading-2 word)\.$", 1),
    ("drv21_bif", RES, r"New sub-statement PROVED \(Lambda = 0\): (the PG clocks have no limit at the bifurcation sphere and cannot be glued, so S18-chart is black-hole-branch only)\.$", 1),
    ("drv22_flag", RES, r"^- S18: GCW1 recorded as information\. (Flag \(not graded\): HIL1's criteria disclose that BHS1 A7's VarOK may be the zero class, which would make S18-chart's integrated statements vacuous \(A22-D4\))\.$", 1),
    # checks, not facts: the later lanes' theorems are not in the spine at this pin (their patches are not applied)
    ("absent_res_hil", RES, r"total_action_stationary|hilbert_variation|wide_total_stationary|hole_total_stationary", 0),
    ("absent_spn_hil", SPN, r"total_action_stationary|hilbert_variation|wide_total_stationary|hole_total_stationary", 0),
]
JS = [("mathlib_rev", MANI, ["packages", 0, "rev"]), ("fcn_doi", FCR, ["doi"]),
      ("v1_dep", V1R, ["deposition_id"]), ("v1_doi", V1R, ["doi"]), ("v1_concept", V1R, ["conceptdoi"])]
COUNTS = [  # (key, path, line pattern): number of matching lines
    ("n_std", AXO, r"^'.+' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$"),
    ("n_axlines", AXO, r"^'.+' (depends on axioms|does not depend on any axioms)"),
    ("n_sorry", AXO, r"sorryAx"),
    ("n_a7lines", AXO, r"^'BHS1\.A7\.[^']+' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$"),
    ("n_mut_err", MUO, r"^BHS1_A7_MUTATE\.lean:\d+:\d+: error"),
    ("n_hil_std", HIL + "hil1_axioms.out", r"^'HIL1\.[^']+' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$"),
    ("n_hil_lines", HIL + "hil1_axioms.out", r"^'HIL1\.[^']+' (depends on axioms|does not depend on any axioms)"),
    ("n_hil_sorry", HIL + "hil1_axioms.out", r"^'.*sorryAx"),
    ("n_a11_std", A11AX, r"^'.+' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$"),
    ("n_a11_lines", A11AX, r"^'.+' (depends on axioms|does not depend on any axioms)"),
]
COMMITS = [("c_a5", R5), ("c_a6", R6), ("c_a7", R7), ("c_a8", R8), ("c_a8c", F8), ("c_drv", RES), ("c_drvc", F19),
           ("c_dec", DEC), ("c_sta", STA),
           ("c_hil", HIL + "VERDICT.md"), ("c_feq", FEQ + "VERDICT.md"), ("c_bhw", BHW + "VERDICT.md"),
           ("c_nva", NVA + "VERDICT.md"), ("c_a11", R11), ("c_pnf", PNF + "VERDICT.md"),
           ("c_p_hil", HIL + "HIL1_SPINE_PATCH.md"), ("c_p_feq", FEQ + "FEQ1_SPINE_PATCH.md"),
           ("c_p_nva", NVA + "NVA1_SPINE_PATCH.md"), ("c_p_a11", B + "BHS1_A11_S18_PATCH.md"), ("c_v1", V1R)]


def git(*a):
    return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True)


def show(pin, path):
    r = git("show", f"{pin}:{path}")
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def clean(s):
    return re.sub(r"\s+", " ", s.replace("**", "").replace("`", "")).strip()


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "BHN2_pin.txt")).read().split()[0]
    F = {}; cache = {}
    def text(p):
        if p not in cache: cache[p] = show(pin, p).replace("`", "")
        return cache[p]
    def put(k, v, src, how):
        if k in F: sys.exit(f"duplicate fact {k}")
        F[k] = {"value": v, "source": src, "read": how}
    for k, path, rx, n in RX:
        rx = rx.replace(" ", r"\s+")
        ms = list(re.finditer(rx, text(path), re.M))
        if len(ms) != n: sys.exit(f"fact {k}: {len(ms)} matches of {rx!r} in {path} at {pin} (want {n})")
        if n == 0: continue                                   # a pattern that must be absent (a check, not a fact)
        put(k, clean(ms[0].group(1)), path, ["regex", rx])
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
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "BHN2_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"{len(F)} facts read at {pin}")


if __name__ == "__main__":
    main()
