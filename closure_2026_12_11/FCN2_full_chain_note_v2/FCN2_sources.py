#!/usr/bin/env python3
"""FCN2 sources (version 2 of the full-chain note FCN1; adapted from FCN1_sources.py with the same logic): read every number and word of the FCN2 note (the assembled, machine-checked conditional chain of
form B, lane FPC1's master theorem full_chain, and the one-stiffness problem it leaves open) from git at one origin pin.

  nice -n 17 python3 -I -B closure_2026_12_11/FCN2_full_chain_note_v2/FCN2_sources.py [PIN]

PIN defaults to FCN2_pin.txt. Each fact is read by script from a committed file at the pin: a JSON path for JSON
files; one regular-expression group for Markdown and text files (whitespace collapsed, Markdown bold and backticks
removed, backticks removed before matching; each pattern must match exactly as often as stated; each space in a pattern matches any run of whitespace);
a count of matching lines for the Lean build outputs; or the last commit that touched a file at the pin (10 hex
digits). Lane EGR1 is optional: if its VERDICT.md exists at the pin, egr_present is 1 and its `## Words` table gives
egr_word (row `lane`: the bold word and the parenthesis after it), egr_const and egr_lawkey (rows `constant
coefficient`, `law-keyed coefficient`: the bold word), egr_limit (row `one-line limit`, plain text, must carry no
number) and its title line gives egr_key; otherwise egr_present is 0 and no other EGR1 fact is written. Version 2 adds:
the version-1 receipt (deposition id, DOI, concept DOI), the fidelity check PNF1's word, the words of the later lanes
used by corrected sentences (HIL1, FEQ1, BHW1, SRA1, TPS1, NVA1) and of the later lanes on the cold term's stiffness
(RCM1, KHL1, FRS1), the spine's S18 readings after A16, the Jeans subtraction and carrier scope from FPC1's Lean
headers, SKY1's word and computer-algebra sentence, TPS1's gauge sentence, the constant of SRA1's Rem_bound, and
version 1's pin and two facts from version 1's committed facts file. Metadata (author, affiliation) come from CLN1's committed Zenodo metadata, as in the SPN1 kit.
Writes FCN2_facts.json. Reads no network. kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled.
Adopts nothing; changes no gate word."""
import json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

C = "closure_2026_12_10/"
FP = C + "FPC1_first_principles_chain/"
FC = FP + "FULL_CHAIN.md"; RF = FP + "RESULT_FULL.md"; CH = FP + "CHAIN.md"
AXO = FP + "fpc1_full_axioms.out"; PRO = FP + "fpc1_full_premises.out"; MUO = FP + "fpc1_full_mutate.out"; BLD = FP + "build_full.sh"
A9 = FP + "RESULT_A9.md"; A10 = FP + "RESULT_A10.md"; A11 = FP + "RESULT_A11.md"; A12 = FP + "RESULT_A12.md"
A13 = FP + "RESULT_A13.md"; A14 = FP + "RESULT_A14.md"; FS = FP + "RESULT_FS.md"; BH = FP + "RESULT_BH.md"
CLO = FP + "RESULT_CLOSED.md"
BA1 = C + "BHS1_black_hole_solution/RESULT_A1.md"; BA4 = C + "BHS1_black_hole_solution/RESULT_A4.md"
BA5 = C + "BHS1_black_hole_solution/RESULT_A5.md"
RES = C + "DRV1_derivation_spine/RESULT.md"; SPN = C + "DRV1_derivation_spine/SPINE.md"
POS = C + "DRV1_derivation_spine/POSTULATES.md"
DEC = C + "CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md"
CS = "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md"
O1 = C + "OSP1_one_stiffness_barotrope_class/RESULT.md"; O2 = C + "OSP2_local_density_key_overlap/RESULT.md"
DJ = C + "DJN1_dynamic_join/RESULT.md"; DJA = C + "DJN1_dynamic_join/RESULT_A1.md"; DJV = C + "DJN1_dynamic_join/JOIN_VERDICT.md"
CT = C + "CTS1_clock_time_stiffness_regrade/VERDICT.md"; SH = C + "SHL1_shell_switch_relaxation/VERDICT.md"
TK = C + "TKS1_theta_keyed_stiffness/VERDICT.md"; FL = C + "FLK1_flat_expansion_keys/VERDICT.md"
EGRV = C + "EGR1_expansion_gradient_regulator/VERDICT.md"
RDR = C + "RDR1_chain_reader/THE_CHAIN_FOR_PHYSICISTS.md"
SPR = C + "SPN1_derivation_spine_note_DRAFT/SPN1_record.json"; SPM = C + "SPN1_derivation_spine_note_DRAFT/SPN1_zenodo_metadata.json"
TOOL = "fable_independent_2026/lean_2026/lean-toolchain"
MANI = "fable_independent_2026/lean_2026/lake-manifest.json"
META = "closure_2026_12_09/CLN1_closure_note_DRAFT/CLN1_zenodo_metadata.json"
# version 2: the version-1 receipt, the fidelity check, later lanes, Lean headers read for scope sentences
V1R = C + "FCN1_full_chain_note_DRAFT/FCN1_record.json"
D11 = "closure_2026_12_11/"
PNFV = D11 + "PNF1_published_note_fidelity/VERDICT.md"
HILV = D11 + "HIL1_hilbert_variation/VERDICT.md"; FEQV = D11 + "FEQ1_field_equations/VERDICT.md"
BHWV = D11 + "BHW1_hole_wide_chart/VERDICT.md"; SRAV = D11 + "SRA1_static_reduction_from_action/VERDICT.md"
TPSV = D11 + "TPS1_two_potential_static/VERDICT.md"; NVAV = D11 + "NVA1_nonvacuity_audit/VERDICT.md"
RCMV = D11 + "RCM1_retained_cold_mass/VERDICT.md"; KHLV = D11 + "KHL1_kids_host_line/VERDICT.md"
FRSV = C + "FRS1_forest_row_split_law/VERDICT.md"; FRSV2 = C + "FRS1_forest_row_split_law/VERDICT_STAGE2.md"
SKYR = C + "SKY1_screen_from_the_action/RESULT.md"; SKYL = "fable_independent_2026/lean_2026/SKY1.lean"
L12 = FP + "FPC1_A12.lean"; LCL = FP + "FPC1_CLOSED.lean"
SRAL = D11 + "SRA1_static_reduction_from_action/SRA1_Weak.lean"
V1F = C + "FCN1_full_chain_note_DRAFT/FCN1_facts.json"   # version 1's facts (its values printed beside the new pin's)

# (key, path, pattern, matches wanted[, group])
RX = [
    # the law and its tie (DRV1's postulate ledger and spine); the footings and fitted constants (FRZ1 closure sheet)
    ("law", POS, r"^\| the law g\^2/\(a0 \+ g\) = g_N, i\.e\. (nu\(y\) = 1/2 \+ sqrt\(1/4 \+ 1/y\)) \(rule 4's statement;", 1),
    ("law_g", POS, r"^\| the law (g\^2/\(a0 \+ g\) = g_N), i\.e\. nu\(y\)", 1),
    ("a0_law", SPN, r"P5 \(the tie (a0 = kappa c sqrt\(G rho\))\)", 1),
    ("p1_choice", POS, r"^\| P1 \| P-action \|[^\n]*\| POSTULATE \((chosen so that the law comes out); the form of the law is a choice, not derived\) \|$", 1),
    ("a0_can", CS, r"Canonical a0 (\d\.\d+e-11)", 1),
    ("a0_alt", CS, r"alt a0 (\d\.\d+e-10) m s\^-2 are never pooled", 1),
    ("kappa", CS, r"kappa = (\d/\d) and \d\.\d+ are FITTED", 1),
    ("share", CS, r"kappa = \d/\d and (\d\.\d+) are FITTED", 1),
    ("F_def", POS, r"AQUAL with F\(s\) = (s - 2 sqrt s \+ 2 log\(1 \+ sqrt s\))\. It is the same law", 1),
    ("mu_def", SPN, r"mu = (F'\(x\^2\) = x/\(1 \+ x\))\. \| P1 \|", 1),
    ("s2b_word", SPN, r"^\| S2b \|[^\n]*\| \*\*(PROVED \(PARTIAL: phi assumed C\^2 on all of R\^3 \(C\^1 for the weak form\); bounded open U only; existence not addressed\))\*\* \(ELV1 patches", 1),
    ("fitted_list", SPN, r"FITTED: (P6 kappa = 1/2, P11 X = 5\.41, P14's L\*, P16's v\*\(0\) and R_3 fraction);", 1),
    # FPC1 A16 (FULL): the word, the premise ledger, the fixed paragraph, the seam, the scope
    ("chain_word", FC, r"^\*\*(FULL CHAIN CLOSED \(CONDITIONAL, with a matter witness\))\.\*\* U1 to U8 hold", 1),
    ("cond_def", FC, r"CONDITIONAL: (true given the premises below, nothing more)\.", 1),
    ("n_top", FC, r"^Machine-derived: fpc1_full_premises\.out\. (\d+) top-level fields \(\d+ own \+ \d+ inherited from A15\) \+ \d+ nested = \d+\.", 1),
    ("n_own", FC, r"^Machine-derived: fpc1_full_premises\.out\. \d+ top-level fields \((\d+) own \+ \d+ inherited from A15\) \+ \d+ nested = \d+\.", 1),
    ("n_inh", FC, r"^Machine-derived: fpc1_full_premises\.out\. \d+ top-level fields \(\d+ own \+ (\d+) inherited from A15\) \+ \d+ nested = \d+\.", 1),
    ("n_nested", FC, r"^Machine-derived: fpc1_full_premises\.out\. \d+ top-level fields \(\d+ own \+ \d+ inherited from A15\) \+ (\d+) nested = \d+\.", 1),
    ("n_fields", FC, r"^Machine-derived: fpc1_full_premises\.out\. \d+ top-level fields \(\d+ own \+ \d+ inherited from A15\) \+ \d+ nested = (\d+)\.", 1),
    ("p_principle", FC, r"^Totals: PRINCIPLE (\d+), RULE \d+, MEASURED \d+, CITED STEP \d+, EXISTENCE / REGULARITY \d+ \(\d+ fields\)\.", 1),
    ("p_rule", FC, r"^Totals: PRINCIPLE \d+, RULE (\d+), MEASURED \d+, CITED STEP \d+, EXISTENCE / REGULARITY \d+ \(\d+ fields\)\.", 1),
    ("p_measured", FC, r"^Totals: PRINCIPLE \d+, RULE \d+, MEASURED (\d+), CITED STEP \d+, EXISTENCE / REGULARITY \d+ \(\d+ fields\)\.", 1),
    ("p_cited", FC, r"^Totals: PRINCIPLE \d+, RULE \d+, MEASURED \d+, CITED STEP (\d+), EXISTENCE / REGULARITY \d+ \(\d+ fields\)\.", 1),
    ("p_exist", FC, r"^Totals: PRINCIPLE \d+, RULE \d+, MEASURED \d+, CITED STEP \d+, EXISTENCE / REGULARITY (\d+) \(\d+ fields\)\.", 1),
    ("p_total", FC, r"^Totals: PRINCIPLE \d+, RULE \d+, MEASURED \d+, CITED STEP \d+, EXISTENCE / REGULARITY \d+ \((\d+) fields\)\.", 1),
    ("a7_total", FC, r"^A7's ClosedPremises: PRINCIPLE \d+, RULE \d+, MEASURED \d+, CITED STEP \d+, EXISTENCE / REGULARITY \d+ \((\d+) fields\)\.", 1),
    ("fix_impl", FC, r"^(This is a closed implication chain, not a derivation of its premises)\.", 1),
    ("fix_vac", FC, r"(The vacuum postulate is equivalent to kappa = 1/2)\. 5\.41 and L\* are measured\.", 1),
    ("fix_meas", FC, r"The vacuum postulate is equivalent to kappa = 1/2\. (5\.41 and L\* are measured)\.", 1),
    ("fix_rules", FC, r"(Rules 5 and 6 are inputs, and action \(A\) cannot produce rule 6's condition) \(A5, A8, A15\)\.", 1),
    ("fix_fitted", FC, r"(kappa = 1/2, 5\.41 and L\* stay FITTED on the gate card)\. The gate card itself", 1),
    ("fix_gate", FC, r"(The gate card itself \(data comparison\) is outside the Lean)\.", 1),
    ("seam_text", FC, r"so on a held clock the two cannot be one constant\. (Rule 6 is an input; this is the one-stiffness problem, stated, not solved)\.", 1),
    ("out_join", FC, r"^- (The falling / held join stays OPEN) \(A8, BHS1\)\.", 1),
    ("out_stiff", FC, r"^- (Einstein's equation is taken with the clock's stiff remainder dropped) \(stated as a theorem, not hidden\)\.", 1),
    ("out_witness", FC, r"It shows (joint satisfiability, not a physical universe)\.", 1),
    ("fc_stale", FC, r"^- 3-D existence \(DRV1 S2b\) and DRV1's (five OPEN rows \(S2b, S10c-disc, S12d, S13d, S14b\)) are unchanged\.", 1),
    ("djn_reading", FC, r"^- Reading: (a time-dependent join of a falling and a held clock does not supply rule 6's condition either)", 1),
    ("build_cmd", FC, r"^(bash build_full\.sh <temp dir>) \(from anywhere\)", 1),
    ("build_threads", BLD, r"^export LEAN_NUM_THREADS=(\d+)$", 1),
    # the Lean outputs of the master theorem
    ("n_decl", AXO, r"^# declarations: (\d+); lines with sorryAx: \d+$", 1),
    ("n_sorry", AXO, r"^# declarations: \d+; lines with sorryAx: (\d+)$", 1),
    ("n_errwarn", AXO, r"^# errors / warnings in the build log: (\d+)$", 1),
    ("n_srcbad", AXO, r"^# sorry / axiom / native_decide in FPC1_FULL\.lean: (\d+)$", 1),
    ("ax_full_chain", AXO, r"^'FPC1Full\.full_chain' depends on axioms: \[([^\]]+)\]$", 1),
    ("twin_word", MUO, r"^## U-M1\n[^#]*?exit 1 -> (FAILS AS REQUIRED)$", 1),
    # the addenda's own words (FPC1)
    ("w_a9", A9, r"^\*\*(SPHERICAL EXISTENCE PROVED \(for the stated class\))\.\*\*", 1),
    ("w_a10", A10, r"^\*\*(CLOCK ON FRW DERIVED \(minisuperspace\))\.\*\*", 1),
    ("a10_scope", A10, r"^This is the (HOMOGENEOUS REDUCED ACTION \(minisuperspace\), not a covariant derivation of the clock's stress tensor)\.", 1),
    ("a10_share", A10, r"5\.41 is not derived: (the share is shown to be constant in time; its value is the initial condition N0/B0), and it stays FITTED\.", 1),
    ("w_a11", A11, r"^\*\*FPC1 A11 \(LOCK\) word: (HELD-CLOCK CLASS STATEMENT PROVED)\.", 1),
    ("a11_clock", A11, r"(Held clock tau = C t, C > 0); in the exponential weak-field form", 1),
    ("a11_rate", A11, r"in the exponential weak-field form (its rate seen by static observers is Q\(r\) = C exp\(-Phi\(r\)\)) \(Qh\)\.", 1),
    ("a11_scope", A11, r"^These are statements about (a held clock of uniform rate and a cold term that is a function of Q alone)\.", 1),
    ("w_a12", A12, r"^\*\*FPC1 A12 word: (JEANS RELATION DERIVED \(in A6's regime: chi not perturbed, its own equation not solved\))\.\*\*", 1),
    ("w_a13", A13, r"^\*\*(BACKGROUND ON AN INTERVAL PROVED \(with a matter witness\))\.\*\*", 1),
    ("w_a14", A14, r"^\*\*(CLOCK ON FRW LOCALISED)\.\*\*", 1),
    ("w_fs", FS, r"^\*\*(STATIC SECTOR REASSEMBLED \(CONDITIONAL\))\.\*\*", 1),
    ("w_bh", BH, r"^\*\*(BLACK-HOLE SECTOR ADDED \(CONDITIONAL\))\.\*\*", 1),
    ("w_closed", CLO, r"^\*\*(CHAIN CLOSED \(CONDITIONAL\))\.\*\* M1 and M2 compile", 1),
    ("ch_link", CH, r"^(The link P7 -> P1 is therefore closed GIVEN rule 6's condition, and cannot be closed without it)\.", 1),
    ("ch_cap", CH, r"(The law's form is a theorem of the cap principle, not of anything deeper)\.", 1),
    # the black hole beyond FPC1 (BHS1) and the spine's row S18
    ("w_bhs_a4", BA4, r"^\*\*(S18: PROVED MODULO NAMED POSTULATE \(Palais\))\.\*\*$", 1),
    ("w_bhs_a5", BA5, r"^\*\*(S18: PROVED MODULO CovariantELForm)\.\*\*$", 1),
    ("a5_prem", BA5, r"^- \*\*The named premise CovariantELForm:\*\* (Eg, ET, EP, Elam are \(A\)'s Euler-Lagrange equations at P = 0, lambda = 0)\.", 1),
    ("a5_limit", BA5, r"^- Not done: (a Lean derivation of the Euler-Lagrange equations from the action itself)\. That needs", 1),
    ("a5_why", BA5, r"from the action itself\. That needs (a variational calculus on Lorentzian manifolds, which Mathlib lacks)\.", 1),
    ("w_bhs_a1", BA1, r"^\*\*(NO JOINED SOLUTION)\.\*\* In action \(A\)", 1),
    ("s18_word", RES, r"^- \*\*S18 \(BHS1 A5\): (OPEN under A9, reason narrowed)\.\*\*", 1),
    ("s18_only", RES, r"^- \*\*S18 \(BHS1 A5\): [^\n]*\n(?:[^\n]*\n)*?[^\n]*(The only premise left is CovariantELForm)\.", 1),
    ("s18_r2", RES, r"^  - Reading 2: (covariant equations PROVED on the chart; EL identification = named premise)\.", 1),
    ("s14b_t3", RES, r"^  - Reading 2: \*\*(S14b-T3 PROVED \(T\^3 only, constant media, outside the counts\))\*\*\.", 1),
    ("s14b_r3", RES, r"^  - (R\^3: OPEN)\.", 1),
    # the derivation spine's own word and counts (DRV1, addenda A11 and A16, its latest)
    ("drv1_last", RES, r"^# DRV1 result: SPINE CLOSED NO, SPINE COMPLETE NO \((A\d+)\)\.", 1),
    ("drv1_word", RES, r"^\*\*Addendum A16 [^*]*\): (SPINE CLOSED: NO\. SPINE COMPLETE: NO\.)\*\*", 1),
    ("s_rows", RES, r"A9's words, not moved; (\d+) rows: \d+ PROVED,", 1),
    ("s_proved", RES, r"A9's words, not moved; \d+ rows: (\d+) PROVED, \d+ PROVED-DISCRETE", 1),
    ("s_disc", RES, r"A9's words, not moved; \d+ rows: \d+ PROVED, (\d+) PROVED-DISCRETE, \d+ COMPLETE-WITH-NUMERICS", 1),
    ("s_cwn", RES, r"\d+ PROVED-DISCRETE, (\d+) COMPLETE-WITH-NUMERICS, \d+ POSTULATE \(P14, P16\), \d+ FITTED \(L\*\), \d+ OPEN \(S2b, S12d, S14b\); new row", 1),
    ("s_post", RES, r"\d+ COMPLETE-WITH-NUMERICS, (\d+) POSTULATE \(P14, P16\), \d+ FITTED \(L\*\), \d+ OPEN \(S2b, S12d, S14b\); new row", 1),
    ("s_fit", RES, r"\d+ POSTULATE \(P14, P16\), (\d+) FITTED \(L\*\), \d+ OPEN \(S2b, S12d, S14b\); new row", 1),
    ("s_open", RES, r"\d+ FITTED \(L\*\), (\d+) OPEN \(S2b, S12d, S14b\); new row S18", 1),
    ("s_open_names", RES, r"\d+ FITTED \(L\*\), \d+ OPEN \((S2b, S12d, S14b)\); new row S18", 1),
    ("s_open18", RES, r"new row S18 \(static hole\) OPEN, so (\d+) OPEN over \d+\.", 1),
    ("s_rows18", RES, r"new row S18 \(static hole\) OPEN, so \d+ OPEN over (\d+)\.", 1),
    ("s15_compact", RES, r"^\*\*Addendum A16 [^\n]*\nSPINE COMPLETE: NO\.\*\* No count or word changes \((\d+ / \d+ / \d+ / \d+ / \d+ / \d+ OPEN; S18 OPEN)\)\.", 1),
    # Carl's decision 2026-12-10 (5.41 read as free; G0b NO-GO; tally), as in SPN1
    ("dec_choice", DEC, r"^1\. (read 5\.41 as free and record G0b as a no-go);", 1),
    ("dec_541", DEC, r"\*\*5\.41\*\* \(the cosmic cold share\) is (a free initial condition of the theory)\.", 1),
    ("dec_g0b", DEC, r"G0b\*\* is recorded as \*\*(NO-GO \(PROVEN\))\*\*", 1),
    ("dec_g0b_why", DEC, r"NO-GO \(PROVEN\)\*\*: (the action cannot deliver rule 6's charge from its own dynamics in the conserved-charge class),", 1),
    ("dec_g0b_letter", DEC, r"that is printed beside: \*\*(on the letter, FAILS / FAILS)\*\*", 1),
    ("t_pass", DEC, r"form B (\d+) PASSES / \d+ FAILS \(G2, G10c, G11a, G13a\)", 1),
    ("t_fail", DEC, r"form B \d+ PASSES / (\d+) FAILS \(G2, G10c, G11a, G13a\)", 1),
    ("t_fails", DEC, r"form B \d+ PASSES / \d+ FAILS \((G2, G10c, G11a, G13a)\)", 1),
    ("t_nd", DEC, r"FAILS \(G2, G10c, G11a, G13a\) / (\d+) NOT DECIDED \(G15, G16\) / \d+ NO-GO \(G0b\)", 1),
    ("t_nd_names", DEC, r"FAILS \(G2, G10c, G11a, G13a\) / \d+ NOT DECIDED \((G15, G16)\) / \d+ NO-GO \(G0b\)", 1),
    ("t_nogo", DEC, r"NOT DECIDED \(G15, G16\) / (\d+) NO-GO \(G0b\)", 1),
    ("t_letter", DEC, r"On the letter, printed beside: (\d+ / \d+ / \d+), unchanged\.", 1),
    ("g0a", DEC, r"^- (G0a PASSES)\.$", 1),
    # the mechanism lanes of the one-stiffness problem: each lane's own words
    ("osp1_door", O1, r"One static door stays open under H alone: (a member stiff below n_2 with its edge today below n_2) \(T3\)\.", 1),
    ("osp1_close", O1, r"below n_2 \(T3\)\. (L closes it; so does F for v >= 80 km/s), since the share", 1),
    ("osp1_scope", O1, r"^(This is a statement about cold terms that are functions of the cold density alone on one held clock)\.", 1),
    ("djn_K", DJ, r"(K is kept as its own parameter) \(the brief's K = 4 pi G is not imposed;", 1),
    ("osp1_word", O1, r"^\*\*(BAROTROPIC CLASS CLOSED \(conditional on H and F\) \+ STATIC LOOPHOLE NAMED)\*\*, on both footings", 1),
    ("osp2_word", O2, r"^\*\*(LOCAL-DENSITY KEYS CLOSED \(conditional on D and the budget bracket\))\*\*, on both footings", 1),
    ("djn1_word", DJ, r"^\*\*DJN1 word: (DYNAMIC LOCK PROVED \+ CHARGE BALANCE \+ SHALLOW WATER)\.\*\*", 1),
    ("djn1_join", DJV, r"So a join that moves, forms or oscillates is \*\*(closed as a keep-out)\*\* for the one-stiffness problem", 1),
    ("djn1a1_w1", DJA, r"^\*\*DJN1 A1 words: (JOIN EQUATIONS PROVED)\. CLOCK-TIME STIFFNESS", 1),
    ("djn1a1_w2", DJA, r"^\*\*DJN1 A1 words: JOIN EQUATIONS PROVED\. (CLOCK-TIME STIFFNESS = TIME-ONLY SWITCH \(PROVED on held zones; the record's closure of time-only switches CITED\))\.\*\*", 1),
    ("djn1_add", DJV, r"^## Addendum \(2026-12-10, later\): (the cited closure of a clock-time stiffness does not hold); see lane CTS1$", 1),
    ("cts_lean", CT, r"^\| Lean \(CTS1\.lean, \d+ declarations\) \| \*\*(SPLIT GROWTH LAW PROVED)\*\* \| same \|$", 1),
    ("cts_r11", CT, r"^\| A1, SHEET ROW R11 \| \*\*(STALE ON THE STANDING KERNEL)\*\* \| same \|$", 1),
    ("cts_capped", CT, r"^\| A1, LATE WINDOW, CAPPED HOST SET \| \*\*(OPEN \(linear response; X-COP unchanged\))\*\*, \[", 1),
    ("cts_win_can", CT, r"^\| A1, LATE WINDOW, CAPPED HOST SET \| [^|]*?(\[[\d.]+, [\d.]+\]) per Mpc \| \*\*OPEN\*\*, \[", 1),
    ("cts_win_alt", CT, r"^\| A1, LATE WINDOW, CAPPED HOST SET \| [^|]*\| \*\*OPEN\*\*, (\[[\d.]+, [\d.]+\]) per Mpc \|$", 1),
    ("cts_uncapped", CT, r"^\| A1, LATE WINDOW, UNCAPPED HOST BOUND \| \*\*(EMPTY BY ROWS)\*\*", 1),
    ("shl_lean", SH, r"^\| Lean \| \*\*(SHELL LAW PROVED)\*\* \(", 1),
    ("shl_rc", SH, r"^\| numbers, addendum A1, both footings \| \*\*(RC BAND: LAYOUT NOT REACHED \(A1\))\*\*; ", 1),
    ("shl_lens", SH, r"^\| numbers, addendum A1, both footings \| [^|]*\*\*(LENS BAND: LAYOUT NOT REACHED \(A1\))\*\*; ", 1),
    ("shl_fold", SH, r"^\| numbers, addendum A1, both footings \| [^|]*\*\*(FOLD FIRST \(A1\))\*\* \|$", 1),
    ("shl_member", SH, r"(The candidate is not a member)\.", 1),
    ("shl_ne", SH, r"^\| numbers, as frozen and first run \| (\*\*NOT EVALUABLE\*\* \(KA4 fails as frozen\)) \|$", 1),
    ("tks_ne", TK, r"^\| numbers, as frozen and first run \| (\*\*NOT EVALUABLE\*\* on both footings) \(KA4 ", 1),
    ("tks_lean", TK, r"^\| Lean \| \*\*(THETA KEY EQUATIONS PROVED)\*\* \(", 1),
    ("tks_num", TK, r"^\| numbers, addendum A1 \| \*\*(LAYOUT UNSTABLE, RATE GROWS WITH k \(A1\))\*\* on both footings \|$", 1),
    ("tks_lane", TK, r"^\| lane, addendum A1 \| \*\*(CLASS CLOSED \(smooth theta-keyed stiffness, stiffer at rest\) \(A1\))\*\* \|$", 1),
    ("flk_lean", FL, r"^\| Lean \| \*\*(FLAT KEY THEOREMS PROVED)\*\* \(", 1),
    ("flk_sym", FL, r"^\| symbol \| \*\*(ELLIPTIC BAND: SYMBOL EXACT)\*\* \|$", 1),
    ("flk_fin", FL, r"^\| finite wavelengths \| \*\*(GROWTH AT GALAXY WAVELENGTHS)\*\* on both footings \|$", 1),
    ("flk_lane", FL, r"^\| lane \| \*\*(CLASS CLOSED \(twice-differentiable expansion-keyed stiffness, stiffer at rest; flat and plateau keys included\))\*\* \|$", 1),
    # version 2: the spine's S18 readings after A16 and the latest addendum's counts
    ("s18_a20", RES, r"^  - Reading 2: (S18-chart PROVED MODULO NAMED CLASSICAL THEOREM \(Carroll \(4\.66\); Hilbert 1915\)), now on", 1),
    ("s18_a20_dom", RES, r"\(Carroll \(4\.66\); Hilbert 1915\), now on (\{r > 0, f < 1\} off the axis, per fixed s)\.", 1),
    ("s18_a21", RES, r"^- \*\*S18 \(BHS1 A10\): (OPEN)\.\*\*", 1),
    ("s18_a22", RES, r"^- S18: GCW1 recorded as information\. (Flag \(not graded\): HIL1's criteria disclose that BHS1 A7's VarOK may be the zero class, which would make S18-chart's integrated statements vacuous) \(A22-D4\)\.", 1),
    ("a22_counts", RES, r"No count or word changes: (\d+ PROVED / \d+ PROVED-DISCRETE / \d+ COMPLETE-WITH-NUMERICS / \d+ POSTULATE \(P14, P16\) / \d+ FITTED / \d+ OPEN \(S2b, S12d, S14b\), plus S18 OPEN)\.", 1),
    # version 2: FPC1's own Lean headers (the Jeans subtraction; the carrier's scope note)
    ("a12_sub", L12, r"of resP = 0 iff (rho_b = -N0, the uniform-source subtraction, an ASSUMPTION)\)", 1),
    ("closed_scope", LCL, r"SCOPE of \(d\): (the clock Lagrangian is A4 / A6's C5-type weak-field carrier) with the covariant composite", 1),
    ("closed_cited", LCL, r"has the same s_q = \+1; (that reduction is CITED, not formalised here)\.", 1),
    # version 2: SKY1 (the screen's kernel)
    ("sky_word", SKYR, r"^\| Lane word \(task vocabulary\) \| \*\*(KEY DERIVED / SCALE NOT FORCED)\*\*:", 1),
    ("sky_cas", SKYL, r"(The variations and the dispersion relations are sympy) \(sky1_derive\.py\); their outputs", 1),
    # version 2: the fidelity check and the later lanes' words (each from its VERDICT.md)
    ("pnf_word", PNFV, r"^\*\*(MISMATCHES FOUND: \d+)\*\* entries beyond the controls", 1),
    ("pnf_fcn_gaps", PNFV, r"The \d+ entries are repeats of \d+ distinct gaps \(SPN1 \d+, FCN1 (\d+), BHN1 \d+\)", 1),
    ("hil_word", HILV, r"^\*\*(HILBERT'S VARIATION PROVED ON THE CHART; STATIONARITY WITHOUT A CITED PREMISE; CERTIFICATE PREMISE DERIVED)\.\*\*$", 1),
    ("hil_zero", HILV, r"^Fact line of block V: \*\*(BHS1 A7's variation class is the zero variation)\.\*\*$", 1),
    ("feq_word", FEQV, r"^\*\*(FIELD EQUATIONS OF THE P = 0 SECTOR DERIVED ON THE CHART ; HOLE REPRODUCED ; FRW EQUATIONS DERIVED ; PREMISE LINK PROVED)\.\*\*", 1),
    ("feq_efe", FEQV, r"So the premise efe is (the action's metric equation \*\*plus baryon dust, minus the clock's stiff remainder)\*\*\.", 1),
    ("feq_clock", FEQV, r"(The premise clock_eq \*\*is\*\* the action's clock equation on FRW)\.", 1),
    ("feq_cond", FEQV, r"(The certificate stays conditional on efe as a premise)\.", 1),
    ("feq_baryon", FEQV, r"^- (\(A\)'s Lean density has no baryon term)\.", 1),
    ("bhw_word", BHWV, r"^\*\*(STATIONARY ON THE WIDE CHART \(THROUGH THE HORIZON\) ; VALUE NON-ZERO OFF THE SOLUTION)\.\*\*$", 1),
    ("sra_word", SRAV, r"^\*\*(EXACT STATIC DENSITY OF \(A\) PROVED ; P ELIMINATION DERIVED FROM THE CHART ACTION ; LINK TO L_static PROVED WITH A NON-ZERO REMAINDER)\.\*\*", 1),
    ("sra_why", SRAV, r"(The cited check \(JOINTS J3\) starts from the weak-field form and verifies algebra on it; it never starts from a metric, a volume element, the clock, the curvature or the field P)\.", 1),
    ("sra_lead", SRAV, r"^- (L_static is not exact on the configuration: it is the leading part, with a remainder first order in Phi)\.", 1),
    ("tps_word", TPSV, r"^\*\*(TWO-POTENTIAL DENSITY PROVED WITH A NON-ZERO REMAINDER ; FIRST-ORDER SLIP DERIVED, THE TWO EQUATIONS GIVE THE ONE-POTENTIAL EQUATION ; EQUATIONS DERIVED FROM THE LEADING ACTION\.\*\* EXACT SLOTS PROVED)\.", 1),
    ("tps_gauge", TPSV, r"\(c_free\)\. (Isotropic gauge is fixed before varying, so the radial metric equation is absent); c = 0 needs", 1),
    ("tps_cited", TPSV, r"^- Still cited: (that the reduced density's N and B equations are \(A\)'s metric equations at P different from zero \(symmetric criticality\); dropping the remainders \(bounded as densities, not as terms in the equations\); the baryon coupling; gam = 0)\.", 1),
    ("tps_c", TPSV, r"^- New open item, stated by a theorem: (the reduced equations leave c free) \(c_free\)\.", 1),
    ("tps_c0", TPSV, r"(c = 0 needs that equation or regularity at the centre)\.", 1),
    # version 2: SRA1's remainder bound, its constant read from the statement of Rem_bound
    ("rem_const", SRAL, r"\|Rem a0 Lam mu K φ q\| ≤ (\d+) \* \|φ\| \* \(q \^ 2 / K \+", 1),
    ("nva_word", NVAV, r"^\*\*(FURTHER DEFECTS FOUND: \d+)\*\* \(", 1),
    ("nva_bg", NVAV, r"DRV1\.Background asks a\(t\) > 0 at every real time\. Two parts proved independently that (it has no member with baryons and rho_L >= 0) \(", 1),
    ("rcm_word", RCMV, r"^\*\*(RETAINED MASS EXCLUDES THE MEMBERS)\*\* \(no suffix\)\.", 1),
    ("khl_word", KHLV, r"^# KHL1 verdict: (NOT EVALUABLE as frozen \(mutation M4 misses the lead's window\); beside it, on the classes: KIDS HOST LINE HOLDS)$", 1),
    ("frs1_word", FRSV, r"^\| lane word, as frozen \| \*\*(NOT EVALUABLE)\*\* \(mutation M1", 1),
    ("frs2_word", FRSV2, r"^\| stage word \| \*\*(FOREST ROW HOLDS AT FLUX LEVEL \(split law; lognormal build; relative to dust\), FRAGILE)\*\* \|$", 1),
    # the reader's document (archived beside the note)
    ("rdr_title", RDR, r"^# (The derivation chain of form B, read for physicists)$", 1),
]
JS = [  # (key, path, json path)
    ("mathlib_rev", MANI, ["packages", 0, "rev"]),
    ("spn_doi", SPR, ["doi"]),
    ("spn_title", SPM, ["metadata", "title"]),
    ("v1_depo", V1R, ["deposition_id"]),
    ("v1_doi", V1R, ["doi"]),
    ("v1_concept", V1R, ["conceptdoi"]),
    ("c_v1_pin", V1F, ["pin"]),
    ("v1_drv1_last", V1F, ["facts", "drv1_last", "value"]),
    ("c_v1_drv1", V1F, ["facts", "c_drv1", "value"]),
]
COUNTS = [  # (key, path, line pattern): number of matching lines
    ("n_std", AXO, r"^'.+' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$"),
    ("n_axlines", AXO, r"^'.+' (depends on axioms|does not depend on any axioms)"),
    ("n_twins", MUO, r"^## U-M\d+$"),
    ("n_twins_fail", MUO, r"^exit 1 -> FAILS AS REQUIRED$"),
]
COMMITS = [  # (key, path): last commit that touched the file at the pin
    ("c_full", FC), ("c_axo", AXO), ("c_rdr", RDR), ("c_dec", DEC), ("c_drv1", RES), ("c_bhs_a4", BA4), ("c_bhs_a5", BA5),
    ("c_osp1", O1), ("c_osp2", O2), ("c_djn1", DJ), ("c_djn1a1", DJA), ("c_djv", DJV), ("c_cts", CT),
    ("c_shl", SH), ("c_tks", TK), ("c_flk", FL),
    ("c_pnf", PNFV), ("c_hil", HILV), ("c_feq", FEQV), ("c_bhw", BHWV), ("c_sra", SRAV), ("c_tps", TPSV), ("c_nva", NVAV),
    ("c_rcm", RCMV), ("c_khl", KHLV), ("c_frs", FRSV), ("c_frs2", FRSV2), ("c_sky", SKYR),
]


def git(*a):
    return subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True, text=True)


def show(pin, path):
    r = git("show", f"{pin}:{path}")
    if r.returncode: sys.exit(f"cannot read {path} at {pin}")
    return r.stdout


def exists(pin, path):
    return git("cat-file", "-e", f"{pin}:{path}").returncode == 0


def clean(s):
    return re.sub(r"\s+", " ", s.replace("**", "").replace("`", "")).strip()


def words_table(text):
    """A lane verdict's `## Words` table: label -> raw cell (the second column), for every row below the header."""
    if "## Words" not in text: sys.exit("EGR1 VERDICT.md has no '## Words' section")
    sec = text.split("## Words", 1)[1].split("\n## ", 1)[0]
    T = {}
    for l in sec.splitlines():
        m = re.match(r"^\|\s*([^|]+?)\s*\|\s*(.+?)\s*\|\s*$", l)
        if not m or set(m.group(1)) <= set("-") or m.group(1) == "word": continue
        if m.group(1) in T: sys.exit(f"EGR1 VERDICT.md: row {m.group(1)!r} twice in '## Words'")
        T[m.group(1)] = m.group(2)
    return T


def bold(cell, paren=False):
    """The bold word of a cell; with paren=True, the parenthesis that follows it directly is kept."""
    m = re.match(r"^\*\*(.+?)\*\*" + (r"(\s*\((?:[^()]|\([^()]*\))*\))?" if paren else ""), cell)
    if not m: sys.exit(f"EGR1 VERDICT.md: no bold word at the start of {cell[:60]!r}")
    return clean(m.group(0))


def egr_facts(text):
    T = words_table(text)
    need = ["lane", "one-line limit", "constant coefficient", "law-keyed coefficient"]
    if any(k not in T for k in need): sys.exit(f"EGR1 VERDICT.md: '## Words' lacks a row of {need}: {sorted(T)}")
    limit = clean(T["one-line limit"])
    if re.search(r"\d", limit): sys.exit("EGR1 one-line limit carries a number; the note reads it as plain text")
    m = re.search(r"^# EGR1 verdict: (.+)$", text, re.M)
    if not m: sys.exit("EGR1 VERDICT.md: title line '# EGR1 verdict: ...' not found")
    def one(rx, sec):
        part = text.split(sec, 1)[1].split("\n## ", 1)[0] if sec in text else sys.exit(f"EGR1 VERDICT.md: no section {sec!r}")
        ms = re.findall(rx.replace(" ", r"\s+"), part, re.M)
        if len(ms) != 1: sys.exit(f"EGR1 VERDICT.md: {len(ms)} matches of {rx!r} in {sec!r} (want 1)")
        return clean(ms[0])
    return dict(egr_key=clean(m.group(1)), egr_word=bold(T["lane"], paren=True), egr_const=bold(T["constant coefficient"]),
                egr_lawkey=bold(T["law-keyed coefficient"]), egr_limit=limit,
                egr_notused=one(r'the lane word would have been "(REGULATOR FOUND IN ONE FORM ONLY)"; it is not used', "## Why the lane word is NOT EVALUABLE"),
                egr_nogo=one(r"^- (This is not a no-go theorem for c\(P\)):", "## What this says about the one-stiffness problem"))


def printed_fields(text):
    """Lean's #print of FPC1Full.FullPremises: its field lines (two-space indent) between 'fields:' and 'constructor:'."""
    m = re.search(r"^structure FPC1Full\.FullPremises : Type\n.*?^fields:\n(.*?)^constructor:", text, re.S | re.M)
    if not m: sys.exit("FullPremises not found in fpc1_full_premises.out")
    lines = [l for l in m.group(1).splitlines() if re.match(r"^  [^ ]", l)]
    return len(lines), sum(1 for l in lines if l.startswith("  FPC1Full.FullPremises."))


def master_conclusions(text):
    m = re.search(r"theorem full_chain \(F : FullPremises\) :\n(.*?)\n\n", text, re.S)
    if not m: sys.exit("master theorem not found in FULL_CHAIN.md")
    return m.group(1).count("∧") + 1


def main():
    pin = sys.argv[1] if len(sys.argv) > 1 else open(os.path.join(HERE, "FCN2_pin.txt")).read().split()[0]
    F = {}; cache = {}
    def text(p):
        if p not in cache: cache[p] = show(pin, p).replace("`", "")   # backticks (code marks) are not text
        return cache[p]
    def put(k, v, src, how):
        if k in F: sys.exit(f"duplicate fact {k}")
        F[k] = {"value": v, "source": src, "read": how}
    for k, path, rx, n in RX:
        rx = rx.replace(" ", r"\s+")
        ms = list(re.finditer(rx, text(path), re.M))
        if len(ms) != n: sys.exit(f"fact {k}: {len(ms)} matches of {rx!r} in {path} at {pin} (want {n})")
        put(k, clean(ms[0].group(1)), path, ["regex", rx])
    for k, path, jp in JS:
        v = json.loads(show(pin, path))
        for p in jp: v = v[p]
        put(k, v, path, ["json"] + jp)
    if json.loads(text(MANI))["packages"][0]["name"] != "mathlib": sys.exit("lake-manifest: package 0 is not mathlib")
    put("lean_tc", text(TOOL).strip().split(":")[-1], TOOL, ["file", "text after the last colon"])
    for k, path, rx in COUNTS:
        put(k, str(len(re.findall(rx, text(path), re.M))), path, ["count of lines", rx])
    put("n_concl", str(master_conclusions(text(FC))), FC, ["count", "conjuncts of the master theorem full_chain"])
    nt, no = printed_fields(text(PRO))
    put("n_top_printed", str(nt), PRO, ["count", "field lines of FPC1Full.FullPremises in Lean's #print"])
    put("n_own_printed", str(no), PRO, ["count", "field lines named FPC1Full.FullPremises.* in Lean's #print"])
    for k, path in COMMITS:
        h = git("log", "-1", "--format=%H", pin, "--", path).stdout.strip()
        if not re.fullmatch(r"[0-9a-f]{40}", h): sys.exit(f"no commit for {path} at {pin}")
        put(k, h[:10], path, ["git log -1 at the pin", path])
    # lane EGR1: optional at the pin
    if exists(pin, EGRV):
        put("egr_present", "1", EGRV, ["git cat-file -e", EGRV])
        for k, v in egr_facts(text(EGRV)).items():
            put(k, v, EGRV, ["'## Words' table and title", k])
        h = git("log", "-1", "--format=%H", pin, "--", EGRV).stdout.strip()
        put("c_egr", h[:10], EGRV, ["git log -1 at the pin", EGRV])
    else:
        put("egr_present", "0", EGRV, ["git cat-file -e", EGRV, "absent at the pin"])
    meta = json.loads(show(pin, META))
    put("creator", meta["metadata"]["creators"][0]["name"], META, ["json", "metadata", "creators", 0, "name"])
    put("affil", meta["metadata"]["creators"][0]["affiliation"], META, ["json", "metadata", "creators", 0, "affiliation"])
    json.dump({"pin": pin, "facts": F}, open(os.path.join(HERE, "FCN2_facts.json"), "w"), indent=1, sort_keys=True)
    print(f"{len(F)} facts read at {pin}; EGR1 verdict at the pin: {'yes' if F['egr_present']['value'] == '1' else 'no'}")


if __name__ == "__main__":
    main()
