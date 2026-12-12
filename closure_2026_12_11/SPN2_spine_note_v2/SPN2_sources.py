#!/usr/bin/env python3
"""SPN2 sources: read every number and word of the SPN2 note (the machine-checked derivation spine of form B: what is
proved, what is postulated, what is fitted) from git at one origin pin.

  nice -n 17 python3 -I -B closure_2026_12_11/SPN2_spine_note_v2/SPN2_sources.py [PIN]

PIN defaults to SPN2_pin.txt. Each fact is read by script from a committed file at the pin: a JSON path for JSON
files, one regular-expression group for Markdown files (whitespace collapsed, Markdown bold and backticks removed;
each pattern must match exactly as often as stated; each space in a pattern matches any run of whitespace), or, for
the spine table, the word cell of one row of SPINE.md's final table (addendum A9, updated through A22) mapped to its
leading word (PROVED-DISCRETE, COMPLETE-WITH-NUMERICS, PROVED, POSTULATE, FITTED, OPEN); version 1's words (SPINE.md
section 1, the A2 words) are read too, for the changes section. Metadata (author, affiliation) come from CLN1's committed Zenodo metadata.
Writes SPN2_facts.json. Reads no network. kappa = 1/2 FITTED, 5.41 FITTED. Footings never pooled. Adopts nothing."""
import json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

D = "closure_2026_12_10/DRV1_derivation_spine/"
RES = D + "RESULT.md"; SPN = D + "SPINE.md"; POS = D + "POSTULATES.md"
E1 = "closure_2026_12_10/ELV1_variation_and_bianchi/RESULT.md"
E1A2 = "closure_2026_12_10/ELV1_variation_and_bianchi/RESULT_A2.md"
E2 = "closure_2026_12_10/ELV2_3d_uniqueness/RESULT.md"
PN = "closure_2026_12_10/PNX1_pn_from_action/RESULT.md"
HL = "closure_2026_12_10/HLZ1_helmholtz_curl_term/RESULT.md"
BS = "closure_2026_12_10/BST1_self_consistency_bootstrap/RESULT.md"
DEC = "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"
CS = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
FRZ = "closure_2026_12_08/FRZ1_record_freeze/FREEZE.md"
TOOL = "fable_independent_2026/lean_2026/lean-toolchain"
MANI = "fable_independent_2026/lean_2026/lake-manifest.json"
CLNR = "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_record.json"
META = "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json"
A9C = D + "FROZEN_CRITERIA_A9.md"
E1A5 = "closure_2026_12_10/ELV1_variation_and_bianchi/RESULT_A5.md"
V1 = "closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/"
V1REC = V1 + "SPN1_record.json"; V1PIN = V1 + "SPN1_pin.txt"
FCNREC = "closure_2026_12_10/FCN1_full_chain_note_DRAFT/FCN1_record.json"
E1A6 = "closure_2026_12_10/ELV1_variation_and_bianchi/RESULT_A6.md"
PNC = "closure_2026_12_11/PNC1_published_note_corrections/"
KM1 = "real_research/khronon_momentum_2026/KM1_khronon_carries_phantom.py"
TPS = "closure_2026_12_11/TPS1_two_potential_static/VERDICT.md"
PNF = "closure_2026_12_11/PNF1_published_note_fidelity/VERDICT.md"
NVA = "closure_2026_12_11/NVA1_nonvacuity_audit/VERDICT.md"
LATER = {  # later lanes listed in the note's section "Since version 1": key -> (verdict file, heading of the word)
    "hil1": ("closure_2026_12_11/HIL1_hilbert_variation/VERDICT.md", "## Word"),
    "feq1": ("closure_2026_12_11/FEQ1_field_equations/VERDICT.md", "## Word"),
    "sra1": ("closure_2026_12_11/SRA1_static_reduction_from_action/VERDICT.md", "## Word"),
    "tps1": ("closure_2026_12_11/TPS1_two_potential_static/VERDICT.md", "## Word"),
    "bhw1": ("closure_2026_12_11/BHW1_hole_wide_chart/VERDICT.md", "## Word"),
    "gcw1": ("closure_2026_12_11/GCW1_gravity_certificate_witness/VERDICT.md", "## The word"),
    "bhs1a11": ("closure_2026_12_10/BHS1_black_hole_solution/RESULT_A11.md", "## Word"),
    "nva1": (NVA, "## Word"),
    "pnf1": (PNF, "## Word"),
}

RX = [
    # the law and its constants (FRZ1 freeze file and closure sheet: the record's frozen law and footings)
    ("law", FRZ, r"the law g\^2 / \(a0 \+ g\) = g_N, i\.e\. (nu\(y\) = 1/2 \+ sqrt\(1/4 \+ 1/y\)), and", 1),
    ("law_g", FRZ, r"the law (g\^2 / \(a0 \+ g\) = g_N), i\.e\. nu\(y\)", 1),
    ("a0_law", FRZ, r"(a0 = kappa c sqrt\(G rho_DE\)) on the two footings", 1),
    ("a0_can", CS, r"Canonical a0 (\d\.\d+e-11)", 1),
    ("a0_alt", CS, r"alt a0 (\d\.\d+e-10) m s\^-2 are never pooled", 1),
    ("kappa", CS, r"kappa = (\d/\d) and \d\.\d+ are FITTED", 1),
    ("share", CS, r"kappa = \d/\d and (\d\.\d+) are FITTED", 1),
    # the action and the derived law (DRV1 postulates and spine)
    ("F_def", POS, r"AQUAL with F\(s\) = (s - 2 sqrt s \+ 2 log\(1 \+ sqrt s\))\. It is the same law", 1),
    ("mu_def", SPN, r"mu = (F'\(x\^2\) = x/\(1 \+ x\))\. \| P1 \|", 1),
    ("field_eq", SPN, r"3-D: (div\(mu\(abs\(grad phi\)/a0\) grad phi\) = 4 pi G rho)\) \|", 1),
    ("nu_derived", SPN, r"PROVED: \*\*(nu is DERIVED from the action in spherical symmetry)\*\*; the action's F is postulated", 1),
    ("n_post", POS, r"^## The irreducible list \((\d+) postulates, \d+ data inputs\)", 1),
    ("n_data", POS, r"^## The irreducible list \(\d+ postulates, (\d+) data inputs\)", 1),
    ("n_post_scope", POS, r"scope the list is therefore (\d+) postulates \(P1, P3-P7, P8', P9-P16\)", 1),
    ("p1_status", POS, r"(POSTULATE \(chosen so that the law comes out; the form of the law is a choice, not derived\))", 1),
    ("lstar", POS, r"\*\*POSTULATE-FITTED, physics not derived by the action\*\* \(A2\): L\* (about \d+ pc) \(G1/G6 reading", 1),
    ("lstar_mut1", POS, r"\(G1/G6 reading, >= [\d.]+ / [\d.]+ pc\); ([\d.]+ pc) for MUT1's member", 1),
    ("h0", RES, r"PD1's committed footings imply H0 = (\d+\.\d+) km/s/Mpc", 1),
    ("omL", RES, r"imply H0 = \d+\.\d+ km/s/Mpc and Omega_L = (\d\.\d+)\.", 1),
    ("zfoot", RES, r"alt: a0 = (c H0 / \(2 sqrt\(8 pi/3\)\)), with", 1),
    ("zbounds", RES, r"with (\d\.\d+ < 2 sqrt\(8 pi/3\) < \d\.\d+), proved from Mathlib's pi bounds", 1),
    ("ratio_words", RES, r"(The two footings' ratio is sqrt\(Omega_L\) for every kappa > 0)\.", 1),
    ("phantom_sign", RES, r"It is \*\*(never negative where rho >= 0)\*\*", 1),
    # spine counts and hygiene (DRV1 RESULT, addendum A2 head)
    ("spine_word", RES, r"^# DRV1 result: (SPINE CLOSED NO, SPINE COMPLETE NO) \(A22\)\.", 1),
    ("n_rows", RES, r"^- \*\*Counts: (\d+) rows; \d+ PROVED, \d+ PROVED \(PARTIAL\), \d+ POSTULATE \(physics", 1),
    ("n_proved", RES, r"^- \*\*Counts: \d+ rows; (\d+) PROVED, \d+ PROVED \(PARTIAL\), \d+ POSTULATE \(physics", 1),
    ("n_partial", RES, r"^- \*\*Counts: \d+ rows; \d+ PROVED, (\d+) PROVED \(PARTIAL\), \d+ POSTULATE \(physics", 1),
    ("n_postrow", RES, r"^- \*\*Counts: \d+ rows; \d+ PROVED, \d+ PROVED \(PARTIAL\), (\d+) POSTULATE \(physics not derived", 1),
    ("n_fitrow", RES, r"S16 = P16\), (\d+) POSTULATE-FITTED \(S17, L\*\), 0 COMPLETE-WITH-NUMERICS", 1),
    ("n_cwn", RES, r"POSTULATE-FITTED \(S17, L\*\), (\d+) COMPLETE-WITH-NUMERICS, \d+ NOT FORMALIZED\.\*\*", 1),
    ("n_nf", RES, r"POSTULATE-FITTED \(S17, L\*\), \d+ COMPLETE-WITH-NUMERICS, (\d+) NOT FORMALIZED\.\*\*", 1),
    ("drv1_ax", RES, r"^- Hygiene: module DRV1/Assemble\.lean \(\d+ theorems\); [^;]+; (\d+ of \d+) theorems show only", 1),
    ("a6_word", RES, r"^QUMOND's second solve is (CLOSED in the weak sense for QUMOND's own field) \(Y1-Y5 PROVED\)", 1),
    ("a6_why", RES, r"S10c-disc stays PROVED\n?\(PARTIAL\), because (the action's own 3-D field equation is AQUAL's, not QUMOND's) \(correction C3\)", 1),
    ("a4_word", RES, r"QUMOND's second solve is split without Riesz transforms into (an exact monopole and a remainder that decays like abs\(x\)\^-3)", 1),
    ("a5_weak", RES, r"^The second solve is (CLOSED in the weak sense) for every continuous W = O\(abs\(x\)\^-3\)", 1),
    ("hl_sparc", HL, r"^\| SPARC, G10a \|.*\| \*\*(NEGLIGIBLE / NEGLIGIBLE)\*\* \|$", 1),
    ("hl_g10a", HL, r"^\| SPARC, G10a \| every graded point \| rms (\+\d\.\d+ / \+\d\.\d+) \(law -> exact field", 1),
    ("hl_hud", HL, r"^\| HUDs \(91\), G10c \|.*\| \*\*(BOUNDED \([^)]*\) / BOUNDED \([^)]*\))\*\* \|$", 1),
    ("n_huds", HL, r"^\| HUDs \((\d+)\), G10c \| R = 3 a_h", 1),
    ("hl_need", HL, r"^\| HUDs \(91\), G10c \|.*\| (-S_A >= \d\.\d+ / \d\.\d+) \| \*\*BOUNDED", 1),
    ("hl_agc", HL, r"^\| AGC 114905, G10c \|.*\| \*\*(NEGLIGIBLE / NEGLIGIBLE)\*\* \|$", 1),
    ("hl_mw", HL, r"^\| Milky Way K_z\(R0, 1\.1 kpc\), G16 exact-field column \|.*\| \*\*(NEGLIGIBLE / NEGLIGIBLE)\*\* \|$", 1),
    ("hl_plain", HL, r"^\*\*Plainly: (the curl term cannot move G10c)\.\*\*", 1),
    ("hl_med", HL, r"lowers the prediction at their graded radius by a median (\d\.\d+) dex \(at most", 1),
    ("hl_max", HL, r"by a median \d\.\d+ dex \(at most (\d\.\d+) at any frozen sweep end", 1),
    ("hl_frac", HL, r"That is about (\d+ / \d+) of what the gate needs\.", 1),
    ("hl_aq", HL, r"^- AQUAL vs QUMOND: (<= \d\.\d+) dex for the HUDs and AGC 114905", 1),
    ("hl_nf", HL, r"^The Helmholtz identification stays (NOT FORMALIZED) in Lean", 1),
    ("hl_m4", HL, r"\*\*M4 \(a0 x 10 on the HUDs\) (DOES NOT BITE)\*\*", 1),
    ("hl_k3", HL, r"median \|T_HLZ1 - T_QX8\| (\d\.\d+ / \d\.\d+) dex over \d+ points", 1),
    ("a3_word", RES, r"^\*\*Addendum A3 [^*]*: SPINE PARTIAL\. (QUMOND's first solve is PROVED on all of R\^3); S10c-disc stays", 1),
    ("a3_n", RES, r"^- Hygiene: module DRV1/Newton\.lean \((\d+) theorems\)", 1),
    ("a3_mut", RES, r"MUTATE \(`drv1_a3_mutate\.out`\): (control \+ \d twins) \(N4", 1),
    ("a3_mut_n", RES, r"each fails exactly its predicted (\d) theorems\. Regressions \(`drv1_a3_regress", 1),
    ("a3_V", RES, r"^- N11: the phantom source (V = nu\(abs\(g_N\)/a0\) g_N) \(0 at g_N = 0\) is continuous on R\^3", 1),
    ("drv1_xax", RES, r"`#print axioms` \d+ of \d+ DRV1 theorems and (\d+ of \d+) cross-library", 1),
    ("drv1_mut_c", RES, r"MUTATE \(`drv1_a2_mutate\.out`\): (\d+) controls and \d+ twins, every twin fails exactly its predicted set", 1),
    ("drv1_mut_t", RES, r"MUTATE \(`drv1_a2_mutate\.out`\): \d+ controls and (\d+) twins, every twin fails exactly its predicted set", 1),
    ("drv1_reg", RES, r"Regressions \(`drv1_a2_regress\.out`\): (\d+) symbolic checks, ALL PASS", 1),
    ("a1_mut", RES, r"\*\*MUTATE: (\d of the \d) step twins match their frozen prediction; S14b's twin is a MISMATCH", 1),
    ("a1_mut_why", RES, r"(S14b's twin is a MISMATCH by one extra theorem)\*\*", 1),
    ("kappa_word", RES, r"^\| kappa = \d/\d \| \*\*(POSTULATE-FITTED)\*\* \| `Scale\.kappa_of_a0` shows", 1),
    # ELV1 (variation, Bianchi), ELV1 A2 (nulls, domains)
    ("e1_s2b", E1, r"^- \*\*S2b: (PROVED \(spherical\))\.\*\* The radial field equation", 1),
    ("e1_s9", E1, r"^- \*\*S9: (PROVED \(flat FRW\))\.\*\* The Christoffel symbols", 1),
    ("e1_n", E1A2, r"^\*\*Residual N \(field nulls\): (PROVED) \(strong form, N3\)\.\*\*", 1),
    ("e1_d", E1A2, r"^\*\*Residual D \(general domains\): (PROVED) \(D5\)\.\*\*", 1),
    ("e1_ax", E1A2, r"`#print axioms` on all (\d+) A2 theorems: propext, Classical\.choice, Quot\.sound only", 1),
    ("e1_core", E1A2, r"For a uniform core the deep limit gives (g ~ sqrt\(r\) and phi ~ r\^\(3/2\)), which is C\^1 and not C\^2", 1),
    # ELV2 (uniqueness)
    ("e2_word", E2, r"^- \*\*\(B\) Uniqueness: (PROVED \(boxes, Dirichlet data\))\.\*\*", 1),
    ("e2_resid", E2, r"\*\*Residuals:\*\* (whole-space uniqueness with a condition at infinity, regions other than boxes, and solutions below C\^1)\.", 1),
    ("e2_c", E2, r"^- \*\*\(C\) Existence and the Helmholtz identification: (NOT FORMALIZED) \(residuals named\)\.\*\*", 1),
    ("e2_ax", E2, r"\| H2 axioms \| `elv2_axioms\.lean` -> `elv2_axioms\.out`: (\d+ / \d+) `#print axioms` lines", 1),
    ("e2_mut", E2, r"\| H4 MUTATE \| `elv2_mutate\.py` -> `elv2_mutate\.out`: (ALL AS PREDICTED) \(after the D3 harness fix\)", 1),
    ("e2_log", E2, r"(Its integral diverges logarithmically), so on all of R\^3", 1),
    # PNX1 (post-Newtonian parameters from the action)
    ("pn_gamma", PN, r"^\| gamma \| (1) \| 1 \| \S+ \| \*\*MATCH\*\* \|", 1),
    ("pn_beta", PN, r"^\| beta \| (1) \| 1 \| \S+ \| \*\*MATCH\*\* \|", 1),
    ("pn_a1w", PN, r"^\| alpha1 \| 0 \| -4 alpha_c \| -4 c14 \| \*\*(MATCH)\*\*\.", 1),
    ("pn_a2w", PN, r"^\| alpha2 \| 0 \| [^|]+ \| [^|]+ \| \*\*(MISMATCH \(formula\))\*\*\.", 1),
    ("pn_a2_bps", PN, r"^\| alpha2 \| 0 \| (alpha_c \(alpha_c - c_2\)/\(2 c_2\)) \|", 1),
    ("pn_a2_diff", PN, r"The two differ by (c14\^2 \(c14 \+ 3 c2\)/\(2 c2 \(2 - c14\)\))\.", 1),
    ("pn_a2_km3", PN, r"KM3's rows differ from the derived 0 by at most (\d\.\de-\d+), the pulsar bound's edge", 1),
    ("pn_a1_km3", PN, r"its rows differ from 0 by at most (\d\.\de-\d+)\. The LLR bound is", 1),
    ("pn_unique", PN, r"Unique solution: (gamma = beta = 1, xi = 0), \(k2, k3, k4\)", 1),
    ("pn_U", PN, r"(The result is GR exactly: G_N = G, gamma = 1, alpha1 = alpha2 = 0)\.", 1),
    ("pn_hold", PN, r"\(chi = 0 imposed\)\.\*\* INCONSISTENT\. \*\*(NOT DERIVABLE)\.\*\*", 1),
    ("pn_hold_miss", PN, r"The missing piece is (the force that holds the clock: the P-sector's khronon current, or rule 6's standing clock)\.", 1),
    ("pn_helm", PN, r"at the BBN edge mu_K = [^:]+: [^;]+; G M mu_K\^2/2 = (\S+ m/s\^2)\.", 1),
    ("pn_ax", PN, r"^- (\d+/\d+) axioms standard \(`pnx1_axioms\.out`\); 0 sorry\.", 1),
    ("pn_mutl", PN, r"lambda = 1/3 inserted\): (alpha1, alpha2 become nonzero) in S-fall", 1),
    ("pn_einstein", PN, r"(the PN field equations are Einstein's, term by term)\.\*\*", 1),
    ("pn_noc", PN, r"It has \*\*no\*\* c1, c2, c3 (aether kinetic term) \(khronometric beta = lambda = 0\)\.", 1),
    # BST1 (self-consistency)
    ("bst_title", BS, r"^# BST1 RESULT: (self-consistency does not fix kappa, X or L\*)$", 1),
    ("bst_n", BS, r"I wrote (\d+) distinct self-consistency closures before solving any of them", 1),
    ("bst_kw", BS, r"^\| kappa \| \*\*(NUMEROLOGY-LEVEL)\*\* \| \*\*NUMEROLOGY-LEVEL\*\* \|", 1),
    ("bst_xw", BS, r"^\| X \| \*\*(NO CLOSURE)\*\* \| \*\*NO CLOSURE\*\* \|", 1),
    ("bst_lw", BS, r"^\| L\* \(form B\) \| \*\*(NO CLOSURE)\*\* \| \*\*NO CLOSURE\*\* \|", 1),
    ("bst_kv", BS, r"kappa = sqrt\(2 pi/3\) Omega_m, giving (\d\.\d+ / \d\.\d+)\. On alt", 1),
    ("bst_krate", BS, r"a random closure of the same form lands in \[0\.30, 0\.70\] (\d+-\d+ %) of the time", 1),
    ("bst_xfix", BS, r"They are the wrong values: (X\* = [^,]+, [^)]+\) and [\d.]+ \(onset\)), where the CMB says", 1),
    ("bst_xcmb", BS, r"\(onset\), where the CMB says (\d\.\d+)\.", 1),
    ("bst_lwhy", BS, r"(The Sun and Pal 4 need disjoint coefficients, so no universal body-keyed L\* exists)\.", 1),
    # Carl's decision 2026-12-10 (5.41 read as free; G0b NO-GO; tally)
    ("dec_choice", DEC, r"^1\. (read 5\.41 as free and record G0b as a no-go);", 1),
    ("dec_541", DEC, r"\*\*5\.41\*\* \(the cosmic cold share\) is (a free initial condition of the theory)\.", 1),
    ("dec_g0b", DEC, r"G0b\*\* is recorded as \*\*(NO-GO \(PROVEN\))\*\*", 1),
    ("dec_g0b_letter", DEC, r"that is printed beside: \*\*(on the letter, FAILS / FAILS)\*\*", 1),
    ("t_pass", DEC, r"form B (\d+) PASSES / \d+ FAILS \(G2, G10c, G11a, G13a\)", 1),
    ("t_fail", DEC, r"form B \d+ PASSES / (\d+) FAILS \(G2, G10c, G11a, G13a\)", 1),
    ("t_fails", DEC, r"form B \d+ PASSES / \d+ FAILS \((G2, G10c, G11a, G13a)\)", 1),
    ("t_nd", DEC, r"FAILS \(G2, G10c, G11a, G13a\) / (\d+) NOT DECIDED \(G15, G16\) / \d+ NO-GO \(G0b\)", 1),
    ("t_nogo", DEC, r"NOT DECIDED \(G15, G16\) / (\d+) NO-GO \(G0b\)", 1),
    ("t_letter", DEC, r"On the letter, printed beside: (\d+ / \d+ / \d+), unchanged\.", 1),
    # version 2: the spine's words at the pin (final table, A9 words, through A22), and what the PROVED rule asks
    ("c_proved", SPN, r"^\| PROVED \| (\d+) \| \|$", 1),
    ("c_pdisc", SPN, r"^\| PROVED-DISCRETE \| (\d+) \| S10c-disc \|$", 1),
    ("c_cwn", SPN, r"^\| COMPLETE-WITH-NUMERICS \| (\d+) \| S13d \(P17\) \|$", 1),
    ("c_post", SPN, r"^\| POSTULATE \| (\d+) \| S12b \(P14\), S16 \(P16\) \|$", 1),
    ("c_fit", SPN, r"^\| FITTED \| (\d+) \| S17 \(L\*\) \|$", 1),
    ("c_open", SPN, r"^\| OPEN \| (\d+) \+ \d+ \| S2b, S12d, S14b; S18 \|$", 1),
    ("c_open18", SPN, r"^\| OPEN \| \d+ \+ (\d+) \| S2b, S12d, S14b; S18 \|$", 1),
    ("n_rows9", SPN, r"Counts after A11 \(A9's words; (\d+) rows\)", 1),
    ("n_rows18", SPN, r"With the new row S18 \((\d+) rows\)", 1),
    ("rule_proved", A9C, r"\*\*PROVED\*\*: (every cited theorem is Lean with only propext / Classical\.choice / Quot\.sound, in the continuum, and every hypothesis is a named postulate \(POSTULATES\.md\) or a stated scope that is the whole of the step's use)\.", 1),
    ("p17", SPN, r"P17 \| numerics \(A10, S13d only\): (standard photon-baryon-neutrino Boltzmann physics and recombination as integrated by CAMB [\d.]+);", 1),
    ("p15", SPN, r"P15 \| rule 5: (Counted once: a hot system holds X times the baryons that fell into it)\.", 1),
    ("res_disc", SPN, r"residual for COMPLETE only: (the continuum limit \(Gamma-convergence of the lattice energy to AQUAL\))", 1),
    ("res_s2b", RES, r"^- S2b: (existence on R\^3 OPEN);", 1),
    ("res_s14b", RES, r"(integrated decay OPEN) \(.MorawetzIntegration. is the decay bound itself, A22-D2\)", 1),
    ("s9_scope", SPN, r"\*\*PROVED \((FRW scope, which is the whole of the step's use); ELV1\)\*\*", 1),
    ("s15_v1", SPN, r"\| (PROVED from the rule) \| P15", 1),
    ("s13b_v1", SPN, r"\| (PROVED \(algebra of QX17B, L297\)) \|", 1),
    ("s8e_v1", SPN, r"\| (PROVED \(a statement that kappa is free\)) \| P5 \|", 1),
    # later lanes (their own words) and the fidelity check of version 1
    ("e1a5_word", E1A5, r"^\*\*(MORAWETZ PROVED \(Minkowski, window class, WITNESSED\))\.\*\*", 1),
    ("e1a4_withdrawn", E1A5, r"\| A4 item 1 \(record correction\) \| \*\*(WITHDRAWN)\*\*: PROVED ON A DEGENERATE CLASS", 1),
    ("e1a4_new", E1A5, r"\| A4 item 1 \(record correction\) \| \*\*WITHDRAWN\*\*: (PROVED ON A DEGENERATE CLASS \(NVA1\))", 1),
    ("pnf_n", PNF, r"^\| SPN1 \| (\d+) \| \d+ \| \d+ \(\d+\) \| \d+ \| \d+ \| \d+ \|", 1),
    ("pnf_faith", PNF, r"^\| SPN1 \| \d+ \| (\d+) \| \d+ \(\d+\) \| \d+ \| \d+ \| \d+ \|", 1),
    ("pnf_strong", PNF, r"^\| SPN1 \| \d+ \| \d+ \| (\d+) \(\d+\) \| \d+ \| \d+ \| \d+ \|", 1),
    ("pnf_ctrl", PNF, r"^\| SPN1 \| \d+ \| \d+ \| \d+ \((\d+)\) \| \d+ \| \d+ \| \d+ \|", 1),
    ("pnf_nlc", PNF, r"^\| SPN1 \| \d+ \| \d+ \| \d+ \(\d+\) \| \d+ \| (\d+) \| \d+ \|", 1),
    ("pnf_nd", PNF, r"^\| SPN1 \| \d+ \| \d+ \| \d+ \(\d+\) \| \d+ \| \d+ \| (\d+) \|", 1),
    ("pnf_gaps", PNF, r"repeats of \d+ distinct gaps \(SPN1 (\d+),", 1),
    ("nva_bg_ask", NVA, r"(asks a\(t\) > 0 at every real time)\. Two parts proved independently that it has no member with", 1),
    ("nva_bg_none", NVA, r"Two parts proved independently that it has (no member with baryons and rho_L >= 0)", 1),
    # version 2, fix round (pin 7630b2d277): TPS1's sentence after its bold word; ELV1 A6's words; PNC1's run of record
    # and the interval member's share as typed in its Lean; KM1's map of the khronometric constants and its window
    ("w2_tps1_tail", TPS, r"ONE-POTENTIAL EQUATION ; EQUATIONS DERIVED FROM THE LEADING ACTION\.\*\* (EXACT SLOTS PROVED)\.", 1),
    ("e1a6_d", E1A6, r"^\| 1\. \(d\) no growing mode \| \*\*(NO GROWING MODE PROVED \(scope: [^*]*\))\*\* \|$", 1),
    ("e1a6_b", E1A6, r"^\| 2\. \(b\) exterior log-Hardy \| \*\*(EXTERIOR LOG-HARDY PROVED \([^*]*\))\*\* \|$", 1),
    ("e1a6_ch", E1A6, r"^\| 2\. \(c\) local energy decay \| uniform host: \*\*(PROVED in the integrated bulk form)\*\*", 1),
    ("e1a6_cg", E1A6, r"Galaxy: \*\*(OPEN \(step: [^*]*\))\*\* \|$", 1),
    ("e1a6_u", E1A6, r"^\| 3\. uniform host Morawetz \| \*\*(MORAWETZ PROVED \([^*]*\))\*\* \|$", 1),
    ("pnc_build", PNC + "pnc1_lane_build.out", r"^(LANE BUILD OK)$", 1),
    ("pnc_axioms", PNC + "pnc1_axioms.out", r"^AUDIT PNC1: (theorems \d+, non-standard \d+)$", 1),
    ("pnc_twins", PNC + "pnc1_twins.out", r"^# (twins failing as required: \d+/\d+; controls compiling: \d+/\d+)$", 1),
    ("pnc_X", PNC + "PNC1_NonVacuity.lean", r"EinsteinFRWOn \(Ioi tb\) 1 1 \((\d+ / \d+)\), E\.n 0 = 1", 1),
    ("km1_map", KM1, r"^\s*(lambda - 1 = eps = c2, alpha = c14), xi = 1;", 1),
    ("km1_window", KM1, r"alpha_1 = -4 c14\), (c14 in \[1e-5, 2\.5e-5\])\.", 1),
]
LINEWISE = {"pn_action"}   # one line, read as is

LINE = [("pn_action", PN, r"^\s+(sqrt\(-g\) \{ .* \} \+ L_m)$", 1)]

JS = [  # (key, path, json path, format)
    ("mathlib_rev", MANI, ["packages", 0, "rev"], None),
    ("cln_doi", CLNR, ["doi"], None),
    ("cln_title", META, ["metadata", "title"], None),
]

# SPINE.md section 1: the 34 rows, each row's status word
ROWS = ["S1", "S2a", "S2b", "S2c", "S3", "S4", "S5", "S6", "S7", "S8a", "S8b", "S8c", "S8d", "S8e", "S9", "S10a", "S10b",
        "S10c", "S10c-disc", "S11a", "S11b", "S12a", "S12b", "S12c", "S12d", "S13a", "S13b", "S13c", "S13d", "S14a", "S14b",
        "S15", "S16", "S17"]
WORDS = ["PROVED (PARTIAL", "POSTULATE-FITTED", "POSTULATE", "PROVED"]


def show(pin, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True)
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def clean(s):
    return re.sub(r"\s+", " ", s.replace("**", "").replace("`", "")).strip()


def row_word(cell):
    c = cell.replace("**", "").strip()
    for w in WORDS:
        if c.startswith(w): return "PROVED (PARTIAL)" if w == "PROVED (PARTIAL" else w
    sys.exit(f"spine row status not recognised: {c[:60]!r}")


FWORDS = ["PROVED-DISCRETE", "COMPLETE-WITH-NUMERICS", "PROVED", "POSTULATE", "FITTED", "OPEN"]


def final_word(cell):
    c = cell.replace("**", "").strip()
    for w in FWORDS:
        if c.startswith(w): return w
    sys.exit(f"final-table word not recognised: {c[:60]!r}")


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "SPN2_pin.txt")).read().split()[0]
    F = {}; cache = {}
    def text(p):
        if p not in cache: cache[p] = show(pin, p)
        return cache[p]
    def put(k, v, src, how, spec=None):
        if k in F: sys.exit(f"duplicate fact {k}")
        F[k] = {"value": v, "source": src, "read": how}
        if spec: F[k]["fmt"] = spec
    for k, path, rx, n in RX + LINE:
        if k not in LINEWISE: rx = rx.replace(" ", r"\s+")
        ms = list(re.finditer(rx, text(path), re.M))
        if len(ms) != n: sys.exit(f"fact {k}: {len(ms)} matches of {rx!r} in {path} at {pin} (want {n})")
        put(k, clean(ms[0].group(1)), path, ["regex", rx])
    for k, path, jp, spec in JS:
        v = json.loads(text(path))
        for p in jp: v = v[p]
        put(k, v, path, ["json"] + jp, spec)
    if json.loads(text(MANI))["packages"][0]["name"] != "mathlib": sys.exit("lake-manifest: package 0 is not mathlib")
    put("lean_tc", text(TOOL).strip().split(":")[-1], TOOL, ["file", "text after the last colon"])
    sec1 = text(SPN).split("## 1. The steps")[1].split("## 2.")[0]
    rows = {}
    for line in sec1.splitlines():
        if not line.startswith("| S"): continue
        cols = line.strip().strip("|").split(" | ")
        if len(cols) != 5: sys.exit(f"spine row with {len(cols)} columns: {line[:40]!r}")
        rows[cols[0].strip()] = cols[3]
    if list(rows) != ROWS: sys.exit(f"spine rows differ from the expected list: {list(rows)}")
    for r in ROWS:
        put("w_" + r.replace("-", ""), row_word(rows[r]), SPN, ["spine row status", r])
    for k, (path, head) in LATER.items():
        rx = re.escape(head) + r"\s+\*\*([^*]+?)\.?\*\*"
        ms = list(re.finditer(rx, text(path), re.M))
        if len(ms) != 1: sys.exit(f"word of {k}: {len(ms)} matches in {path} at {pin} (want 1)")
        put("w2_" + k, clean(ms[0].group(1)), path, ["regex", rx])
    rec = json.loads(text(V1REC))
    put("v1_dep", str(rec["deposition_id"]), V1REC, ["json", "deposition_id"])
    put("v1_doi", rec["doi"], V1REC, ["json", "doi"])
    put("v1_concept", rec["conceptdoi"], V1REC, ["json", "conceptdoi"])
    put("v1_pin", text(V1PIN).split()[0], V1PIN, ["file", "first word"])
    put("fcn_doi", json.loads(text(FCNREC))["doi"], FCNREC, ["json", "doi"])
    fin = text(SPN).split("## Final table")[1].split("\nCounts (34 rows) after A10")[0]
    frows = {}
    for line in fin.splitlines():
        if not line.startswith("| S"): continue
        cols = line.strip().strip("|").split(" | ")
        frows[cols[0].strip().split(" ")[0]] = cols[1]
    if list(frows) != ROWS + ["S18"]: sys.exit(f"final-table rows differ from the expected list: {list(frows)}")
    for r in frows:
        put("fw_" + r.replace("-", ""), final_word(frows[r]), SPN, ["final table word", r])
    meta = json.loads(show(pin, META))
    put("creator", meta["metadata"]["creators"][0]["name"], META, ["json", "metadata", "creators", 0, "name"])
    put("affil", meta["metadata"]["creators"][0]["affiliation"], META, ["json", "metadata", "creators", 0, "affiliation"])
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "SPN2_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"{len(F)} facts read at {pin}")


if __name__ == "__main__":
    main()
