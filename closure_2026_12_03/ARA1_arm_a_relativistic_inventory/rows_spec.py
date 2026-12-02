#!/usr/bin/env python3
"""ARA1: row names, prose and notes for INVENTORY.md (writes rows.json). Cells live in evidence_A/B.json."""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BANNER = ("> **The Gaia DR4 wide-binary fit carried NO registered label when this was written.** The registered primary fit "
          "of 2026-12-02 (statistical error only; DOI 10.5281/zenodo.24760341) has no sigma_sys(b), no seed label, no NSS-off "
          "rung, no R result and no label on either footing. No cell below scores any theory against it. kappa = 1/2 FITTED; "
          "the share 5.41 FITTED; footings never pooled; rule 6 stays ADOPTED; this inventory adopts nothing.")

head = [
    "# ARA1 — INVENTORY: relativistic completions whose wide-binary limit is the registered Arm A kernel",
    "",
    BANNER,
    "",
    "Criteria: `FROZEN_CRITERIA.md` (commit 0503044938). Record cells cite `path:line` at the pinned commit **8231835034** "
    "(read with `git show`); literature cells cite a reference and the look-up record in `lookups/` that holds its text. "
    "Every cell is checked by `ara1_check.py` (quote on its cited line or in its look-up record; word allowed for its "
    "column; word not contradicted by its quote; this file equal to the evidence files). Built by `ara1_build.py` from "
    "`rows.json`, `evidence_A.json` and `evidence_B.json`; do not edit the tables by hand.",
    "",
    "**Arm A's kernel** (Amendment 10): one-field AQUAL with the Galactic external field, nu(y) = 1/(1 - exp(-sqrt y)), "
    "a0 = 9.36e-11 (canonical) / 1.13e-10 m/s^2 (alt), g_ext = 1.778e-10 m/s^2, no coherence length. Its registered "
    "band: gamma_v 1.1614-1.1814 canonical, 1.1917-1.2267 alt.",
    "",
    "**Columns.** WB: does the wide-binary limit reduce to Arm A's kernel (REDUCES / REDUCES ONLY BY CHOICE / DOES NOT "
    "REDUCE / NOT EVALUATED). A0: a0 = kappa c sqrt(G rho) BUILT IN / INPUT ONLY / EXCLUDED. NP: NO PARTICLE / PARTICLE. "
    "SS Solar System; MW the Gaia DR4 Milky Way curve through the registered scorers only; RC rotation curves and RAR; "
    "LG lensing; GW gravitational-wave speed; CL clusters; CM CMB-era; HL health: PASSES / FAILS / NOT DECIDED / NOT "
    "EVALUATED. Literature cells are PROVISIONAL (read through a fetch tool, not in full by a person); their text is the "
    "look-up record's, which may paraphrase the source.",
    "",
]

A = [
    ("A1", "Arm A's kernel itself: one-field AQUAL-EFE, nu = 1/(1 - exp(-sqrt y)), no length (Amendment 10; a field equation, no action)",
     ["Defined in `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` Amendment 10 (line 900) and coded in `aqual_efe_full_solve_2026.py` (`def nu`)."],
     ["The record's exact-AQUAL quadrupole for this kernel: 7.70x (canonical) and 8.83x (alt) the Park 2026 two-sigma ceiling at g_ext = 2.32e-10 (`hunt_2026/f24_aqual_quadrupole_rar_kernel.out` lines 8 and 11); the prereg's gate G01 figure 4-5x was computed for the exact exponential mu = 1 - exp(-x) (`qwen_claude_field_theory/closure_2026/g00_contract.md` line 7), not for this nu.",
      "Carried by a dynamical clock the same kernel fails a health condition (`real_research/reviews/THE_THEORY_AS_IT_STANDS_2026-09-22.md` line 275)."]),
    ("A2", "The bare law of form B, unscreened: AQUAL with mu = x/(1+x) (v3 / v3s at Lstar -> 0; form A; readings E2, CW1, DR4BR1 BL)",
     ["The record names this reading Arm A's (`prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md` lines 11-12); its kernel is not Arm A's (`covariant_push_2026_10_22/V3_FULL_PICTURE.md` line 81: no transfer of passes between kernels)."],
     ["Its own wide-binary numbers: E2 AQUAL 1.167 / 1.199 at the primary field, inside Arm A's band on each footing (NOTE line 71); 1.145 / 1.173 at the alternative field (line 72); CW1 plain QUMOND 1.149 / 1.208; DR4BR1 BL with this kernel 1.1925 / 1.2325, above the band top (`closure_2026_11_25/DR4BR1_outcome_branch_registry/README.md` lines 25-26). WB reads DOES NOT REDUCE because the kernel differs; it is the nearest relative.",
      "The record's statement of the whole class: `rebuild_2026_10_22/AX1_action_for_law/README.md` line 1, NO UNSCREENED ACTION GIVES THE LAW AND PASSES THE SOLAR SYSTEM."]),
    ("A3", "v3 -> v3s -> v3s with the Pi^6 blend (the law's adopted action; screened by Lstar >= 21.7 / 22.9 pc)",
     ["Action: `closure_2026_11_07/FINAL_THEORY_2026_11_07.md` line 17; equations `closure_2026_11_06/EQUATIONS_IN_ORDER.md`. Static limit at Lstar -> 0 is AQUAL with mu = x/(1+x) (row A2)."],
     ["The screen's purpose in the record's words is quoted in MISSING.md."]),
    ("A4", "Form B (rules 1-6; PAPER72; the bounded closure statement BCS1)",
     ["Form: `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md`; rule 6 `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`."],
     ["The adopted form of the record. Its wide-binary prediction is Newtonian (CQ2), the opposite end from Arm A."]),
    ("A5", "Form B family, joint members (NOGO1 setting; JCL1 doors TDK1, MSE1, KRR1, FLH1, AEK1, OUT1, TCM1, CKC1; SLP1; NEON01-07)",
     ["Setting: `closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md` line 18. Verdict: `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md` line 14 (NOT CONSTRUCTIBLE in form B's action family)."],
     ["Members differ: TDK1 and NEON05 pass the static Solar System; NEON05 passes c_T; SLP1 passes its ghost gate before its key closed. The row word is the strongest common reading; see the member files."]),
    ("A6", "THE COMPLETION v4-v10 (AeST embedding carrying the Route A kernel)",
     ["`opus_48_extended_research/papers/THE_COMPLETION.md` (v9 DOI 10.5281/zenodo.21895046; v10 errata 2026-11-25). Its section 1.1 names the kernel nu_RAR exactly (`hunt_2026/SUPPORT_BRIEF_FOR_ASTRA_2026-09-04.md` line 45)."],
     ["The one relativistic completion in the record whose quasi-static limit is Arm A's kernel. Its own v10 says it is no longer a viable field theory (`STANDING.md` lines 110-113). Also: the preferred-frame parameter alpha1 = -2(K_B+2), untunable (`qwen_claude_field_theory/closure_2026/V9_PPN_KILL_VERDICT.md` line 27)."]),
    ("A7", "The generalised completion (v9 plus the aether couplings c2, c4)",
     ["`qwen_claude_field_theory/closure_2026/THE_GENERALIZED_COMPLETION.md` line 12."], []),
    ("A8", "FC-AeST family (exact-exponential kernel; FC-FINAL with the sharp mu_10)",
     ["`qwen_claude_field_theory/closure_2026/FC_AEST/THEORY.md` line 19; `qwen_claude_field_theory/fc8_closure_2026/FROZEN_CANDIDATE.md` lines 33-34."],
     ["The sharp kernel passes Cassini Q2 (STATUS.md line 100) and in the same stroke predicts Newtonian wide binaries (line 193): the record's first statement of the Cassini-wide-binary lock."]),
    ("A9", "York / CMC MOND (khronometric with a global York time)",
     ["`qwen_claude_field_theory/theory_2026/york/CANDIDATE_ACTION.md` lines 35 and 45."], []),
    ("A10", "MMG / 2-DOF constraint MOND (PAPER2)",
     ["`qwen_claude_field_theory/FINAL_THEORY_MMG_CONSOLIDATED_2026-08-27.md` line 20; label withdrawn (line 4)."], []),
    ("A11", "Nonlocal: Deffayet-Woodard kernels and CCNL-MOND",
     ["`qwen_claude_field_theory/closure_2026/audit_deffayet_woodard_nonlocal_2026.md` line 7; `.../candidate_ccnl_2026/CCNL_MOND_CANDIDATE.md` line 34 (dead at gate 7, line 12)."], []),
    ("A12", "Bimetric / BIMOND as written in the record (CFG232 door 13; WF2 derivative bimetric)",
     ["`qwen_claude_field_theory/closure_2026/bimetric_secondfield/WF2_DERIVATIVE_BIMETRIC_GATE_REPORT_2026-09-09.md` lines 9-10."], []),
    ("A13", "Modified inertia (MI) branch (the published MI action and its gated wide-binary branch)",
     ["`STANDING.md` line 1164; closed as physics by lensing (`STANDING.md` line 398; prereg line 839)."], []),
    ("A14", "THE_ACTION 2026-09-05 (Arm B: khronometric clock, MOND scalar, coherence length xi)",
     ["`qwen_claude_field_theory/closure_2026/THE_ACTION_2026-09-05.md` line 8; structure declared CARRIER (prereg line 1256)."],
     ["Its NP word is PARTICLE because its section 7 adds a thermal relic; that completion is itself closed (`STANDING.md` line 378). Without section 7 the action has no particle."]),
    ("A15", "C-H and C-H/K (the G03 covariant action; L340)",
     ["`qwen_claude_field_theory/closure_2026/g03_covariant_action_2026/ACTION.md` line 97; `real_research/reviews/THE_THEORY_AS_IT_STANDS_2026-09-22.md` line 267."], []),
    ("A16", "Settling model and Arm C (hierarchical ownership; rules, not actions)",
     ["Arm C: prereg Amendment 13 (lines 1286-1300); settling model `campaign_fresh_gravity/WORKING_MODEL_SETTLED_PHANTOM_2026-10-06.md` line 11."], []),
    ("A17", "Derivation chain (Amendment 14; DR4BR1 branch BS)",
     ["Prereg lines 1413-1414; action `real_research/derivation_chain_2026/README.md` line 31."], []),
    ("A18", "Filtered QUMOND rules (KT16/17; CZ local and tidal rules; field equations with no action)",
     ["`rebuild_2026_10_22/KT17_mond_radius_filter/README.md` line 5; `claude_goal_2026_11_03/CZ5_local_rule_3d_regrade/README.md` line 1 (no filter form survives)."], []),
    ("A19", "Route E (cold sector; retired 2026-11-01)",
     ["`rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md`; final grade `rebuild_2026_10_22/FG1_final_grade/README.md` line 1."], []),
    ("A20", "Tidal-khronon (Gen-1; Gen-2 repair)",
     ["`qwen_claude_field_theory/theory_2026/RESEARCH_STATUS_FROZEN.md` line 7."], []),
    ("A21", "Particle families (Path A dark medium, quarantined; QX28; HF1/HC1; nuHDM): listed, not candidates",
     ["`particle_path_a/README.md` line 1; `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv` rows R16, R18, R22."],
     ["Members differ (HC1 passes Cassini, QX28 inherits the AQUAL quadrupole failure). Excluded from the missing statement by the no-particle rule."]),
]

B = [
    ("B1", "AQUAL / RAQUAL (Bekenstein & Milgrom 1984)", [], ["Record's grade of the same class: `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv` row R01. Bekenstein & Milgrom 1984 itself could not be fetched; its statements come through later papers."]),
    ("B2", "TeVeS (Bekenstein 2004; Sanders' stratified and biscalar forms as precursors)", [], ["Record's grade: EW1 row R03 (FAIL on GW170817)."]),
    ("B3", "BIMOND (Milgrom 2009)", [], ["Record's grade: EW1 row R02; the record's own bimetric forms are row A12."]),
    ("B4", "Nonlocal metric MOND (Deffayet, Esposito-Farese & Woodard 2011/2014; Deffayet & Woodard 2025)", [], ["Record's grade: EW1 row R09; the record's own nonlocal kernels are row A11."]),
    ("B5", "AeST (Skordis & Zlosnik 2021)", [], ["Record's grade: EW1 row R04 (fails Q2 through its AQUAL limit, AX1). The record's AeST embedding with Arm A's kernel is row A6."]),
    ("B6", "Khronon MOND (Blanchet & Marsat 2011; dynamics by Flanagan 2023)", [], ["Record's grade: EW1 row R07. With beta = lambda = 0, alpha2 has (beta + lambda) in its denominator (BB15 eqs. 15-16)."]),
    ("B7", "Horava-MOND (Sanders 2011; Bonetti & Barausse 2015)", [], []),
    ("B8", "Relativistic khronon theory (Blanchet & Skordis 2024; Khronon-Tensor 2025)", [], ["The literature parent of the record's v3 / v3s (`closure_2026_11_06/EQUATIONS_IN_ORDER.md` lines 22 and 57-58 cite BS24). Its weak-field equation is AQUAL-type with a mass term (BS24 eq. 35)."]),
    ("B9", "Generalised Einstein-aether MOND (Zlosnik, Ferreira & Starkman 2007)", [], ["Record's grade: EW1 row R06 (FAIL on GW170817 through c13)."]),
    ("B10", "Arm A's kernel in the quasi-static limit, theory-independent (inherited by every AQUAL or QUMOND limit with this nu)", [],
     ["Also in the look-up: Desmond, Hees & Famaey 2024 (Q2 = 29.2e-27, 8.7 sigma); Park et al. 2026 (Q2 = 3.41e-26, 15.0 sigma fiducial, 2.8-15.9 sigma over mass-to-light models). Banik et al. 2024's force boost 1.351 (AQUAL, a0 = 1.2e-10, g_e = 1.8 a0) is a non-relativistic prediction; no relativistic theory has published its own wide-binary prediction (look-up Q3)."]),
]

tail = [
    "## Also swept, not made rows",
    "",
    "Named by the sweeps with their record verdicts; each fails or is incomplete on its own terms and none has a wide-binary limit at Arm A's kernel:",
    "HY1 hybrid (`closure_2026_11_08/HY1_hybrid_law_plus_component/RESULT.md` line 30: rotation curves FAIL at every kappa);",
    "CFG740 stiff hedgehog (`campaign_fresh_gravity/CFG740_sealed_wb_slope2/README.md` line 17: gamma_v - 1 about 9e-4 at 50 kAU);",
    "AC2 / AC2q candidate successor (`closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv` row R11: static = v3s);",
    "CD26-4 / CD26-5 common action (`real_research/common_action_2026_09_26/README.md` line 3: the complete theory remains open);",
    "FC-KH (`qwen_claude_field_theory/closure_2026/fc_kh_terminal/FINAL_REPORT.md` lines 10-11: incurable gradient instability);",
    "PAPER24/25 disformal clock (`STANDING.md` line 340: dead on GW170817);",
    "the acceleration-trigger carrier AT1-AT4 (a rule; `real_research/acceleration_trigger_2026/README.md` line 7).",
    "",
    "kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.",
]

json.dump({"head": head, "titleA": "Table A — actions and field equations already in the record",
           "titleB": "Table B — published relativistic completions of AQUAL-type gravity (literature, PROVISIONAL)",
           "A": [{"id": i, "name": n, "prose": p, "notes": t} for i, n, p, t in A],
           "B": [{"id": i, "name": n, "prose": p, "notes": t} for i, n, p, t in B],
           "tail": tail}, open(os.path.join(HERE, "rows.json"), "w"), indent=1, ensure_ascii=False)
print("rows.json written")
