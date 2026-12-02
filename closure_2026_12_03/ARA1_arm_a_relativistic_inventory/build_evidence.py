#!/usr/bin/env python3
"""ARA1: write evidence_A.json (record cells) and evidence_B.json (literature cells).

The Gaia DR4 wide-binary fit carried NO registered label when this was written; no cell scores a theory against it.
Every table-A cell cites path:line at the pinned commit and a quote that must be on that line (ara1_check.py, A1);
every table-B cell cites a reference and a text that must be in its look-up record (B1). Cells were drafted from the
lane's two read-only record sweeps and three literature look-ups (all on Opus) and re-read here by the checker.
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
PINNED = "8231835034"

PRE = "prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md"
STD = "STANDING.md"
README = "README.md"
NOTE = "prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md"
FT = "closure_2026_11_07/FINAL_THEORY_2026_11_07.md"
EW1 = "closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv"
V3V = "covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md"
ADV = "finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md"
AX1 = "rebuild_2026_10_22/AX1_action_for_law/README.md"
AX1A = "rebuild_2026_10_22/AX1_action_for_law/AUDIT.md"
CQ2 = "cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md"
FB = "closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md"
MWR = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md"
BRR = "closure_2026_11_25/DR4BR1_outcome_branch_registry/README.md"
JCL = "closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md"
TC = "opus_48_extended_research/papers/THE_COMPLETION.md"
CL = "qwen_claude_field_theory/closure_2026/"
YK = "qwen_claude_field_theory/theory_2026/york/"
FC8 = "qwen_claude_field_theory/fc8_closure_2026/"
MMG = "qwen_claude_field_theory/FINAL_THEORY_MMG_CONSOLIDATED_2026-08-27.md"
P2 = "qwen_claude_field_theory/papers_2026/PAPER2_mmg_conditional_closure.md"
SYN = "real_research/reviews/THE_THEORY_AS_IT_STANDS_2026-09-22.md"
FI = "fable_independent_2026/"
CT2 = "complete_theory_2026_11_04/CT2_local_gravity/CT2_REPORT.md"
DC = "real_research/derivation_chain_2026/README.md"
WM = "campaign_fresh_gravity/WORKING_MODEL_SETTLED_PHANTOM_2026-10-06.md"

A = []


def c(row, col, word, path=None, line=None, quote="", looked=""):
    e = {"table": "A", "row": row, "col": col, "word": word}
    if path:
        e.update(path=path, line=line, quote=quote)
    else:
        e.update(looked=looked, quote="")
    A.append(e)


NE_MW = "the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row"

# ---------------- A1 Arm A's kernel itself
r = "A1"
c(r, "WB", "REDUCES", PRE, 1093, "nonlinear AQUAL-EFE solve of the frozen kernel taken as modified gravity with no coherence")
c(r, "A0", "INPUT ONLY", PRE, 1067, "FITTED, NOT DERIVED.")
c(r, "NP", "NO PARTICLE", PRE, 1093, "taken as modified gravity with no coherence")
c(r, "SS", "FAILS", "hunt_2026/f24_aqual_quadrupole_rar_kernel.out", 8, "= 7.70x ceiling, 21.4 sigma above Park central")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT DECIDED", STD, 388, "SPARC discs prefer the spherical algebraic relation")
c(r, "LG", "NOT EVALUATED", looked="a non-relativistic field equation defines no light bending (AX1 AUDIT.md line 33); no record line scores its lensing")
c(r, "GW", "NOT EVALUATED", looked="non-relativistic; CT2_REPORT.md line 75: GW speed not defined for the law")
c(r, "CL", "FAILS", STD, 355, "The kernel leaves 1.65–2.0× the baryons at R500 on real X-COP.")
c(r, "CM", "NOT EVALUATED", looked="no CMB-era row for the bare kernel without a cold component in the Amendment 10 lane")
c(r, "HL", "PASSES", PRE, 720, "elliptic, ghost-free, subluminal")

# ---------------- A2 the bare law of form B (mu = x/(1+x)) unscreened: v3/v3s at Lstar -> 0, form A
r = "A2"
c(r, "WB", "DOES NOT REDUCE", NOTE, 71, "1.167")
c(r, "A0", "INPUT ONLY", AX1, 33, "by hand in every class.")
c(r, "NP", "NO PARTICLE", V3V, 8, "No dark-matter particle.")
c(r, "SS", "FAILS", README, 183, "the unscreened law fails")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "PASSES", FB, 25, "| Rotation curves (SPARC) | pass |")
c(r, "LG", "NOT DECIDED", FB, 32, "LAW LEVEL HOLDS by the frozen gate (the blind regrade reads NOT SEPARATED on canonical)")
c(r, "GW", "NOT EVALUATED", looked="no record line computes c_T for v3 at Lstar -> 0; FINAL_THEORY line 38 is for the screened action")
c(r, "CL", "FAILS", FB, 29, "fail, +0.4675 / +0.4345 dex")
c(r, "CM", "FAILS", FB, 27, "fail: needs a cold component of 5.41 times the baryons")
c(r, "HL", "NOT EVALUATED", looked="THEORY_V3_DRAFT.md H4/I1 grade v3 with the stiffness; no health lane at Lstar -> 0")

# ---------------- A3 v3 -> v3s -> v3s + Pi^6 blend (the law's adopted action, screened)
r = "A3"
c(r, "WB", "DOES NOT REDUCE", CQ2, 7, "v3s wide binaries are screened and Newtonian")
c(r, "A0", "INPUT ONLY", ADV, 8, "a0 is put in by hand.")
c(r, "NP", "NO PARTICLE", V3V, 8, "No dark-matter particle.")
c(r, "SS", "PASSES", FT, 36, "| Cassini, planets | PASS, margin >= 4.8e7 |")
c(r, "MW", "NOT EVALUATED", looked=NE_MW + "; the 10-24 K_z FAIL (V3S_FINAL_VERDICT line 49) predates DR4")
c(r, "RC", "PASSES", FT, 40, "PASS both footings, rms 0.054-0.056 dex")
c(r, "LG", "PASSES", FT, 41, "Galaxy lensing = dynamics (KiDS, gas measured by kinetic SZ) | PASS")
c(r, "GW", "PASSES", AX1A, 41, "c_T = c (C8)")
c(r, "CL", "FAILS", V3V, 45, "FAIL (data robust; no μ_K fixes it, S4)")
c(r, "CM", "FAILS", V3V, 46, "FAIL (512³ production pending, §5)")
c(r, "HL", "NOT DECIDED", ADV, 24, "Constraints act instantaneously")

# ---------------- A4 form B (rules 1-6)
r = "A4"
c(r, "WB", "DOES NOT REDUCE", BRR, 15, "form B (screened): Newtonian")
c(r, "A0", "INPUT ONLY", FB, 18, "a0 = kappa c sqrt(G rho_DE) with kappa = 1/2 FITTED")
c(r, "NP", "NO PARTICLE", FB, 10, "never a particle")
c(r, "SS", "PASSES", FB, 26, "pass, carried (B equals the law inside the truncation radius)")
c(r, "MW", "NOT DECIDED", MWR, 24, "vector LEVEL (chi2 form B 7.72, best predicted halo 7.24, Delta -0.48)")
c(r, "RC", "PASSES", FB, 25, "pass, rms 0.0563 / 0.0558 against a line of 0.0660")
c(r, "LG", "FAILS", FB, 32, "fail on B21's pooled points, worst -0.635 dex")
c(r, "GW", "NOT EVALUATED", looked="no c_T row for form B as such (SCORECARD, PAPER72); v3s's line holds inside the truncation radius")
c(r, "CL", "FAILS", FB, 34, "fail: ZN4 +4.41 with statistics only")
c(r, "CM", "PASSES", FB, 27, "pass: that component is in B")
c(r, "HL", "NOT DECIDED", STD, 102, "Form B is not a complete relativistic theory.")

# ---------------- A5 form-B family joint members (NOGO1 / JCL1 doors, SLP1, NEON01-07)
r = "A5"
c(r, "WB", "NOT EVALUATED", looked="no wide-binary line in the RESULT / THEOREM files of TDK1, MSE1, KRR1, FLH1, AEK1, OUT1, TCM1, CKC1, SLP1, NEON01-07")
c(r, "A0", "INPUT ONLY", JCL, 9, "kappa = 1/2 FITTED")
c(r, "NP", "NO PARTICLE", JCL, 8, "Cold dark energy is a gravitating field component, never a particle.")
c(r, "SS", "NOT DECIDED", "closure_2026_11_28/TCM1_tensor_cone_matched/RESULT.md", 128, "NOT EVALUABLE")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT EVALUATED", looked="the joint lanes grade cosmology and the halo joint, not rotation curves")
c(r, "LG", "FAILS", "closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md", 13, "STILL FAILS")
c(r, "GW", "NOT DECIDED", "closure_2026_11_24/TDK1_tidal_keyed_stiffness/RESULT.md", 19, "FAILS LINEAR, SELF-SCREENED (AMPLITUDE-DEPENDENT)")
c(r, "CL", "NOT EVALUATED", looked="JOINT_CLOSURE_STATEMENT.md section 6 lists clusters under AEK1 as not computed")
c(r, "CM", "FAILS", "closure_2026_11_24/TDK1_tidal_keyed_stiffness/RESULT.md", 21, "FAILS COSMOLOGY")
c(r, "HL", "FAILS", "neon_push/work/NEON06_conformal_repulsion_triage/RESULT.md", 20, "HEALTH FAILS")

# ---------------- A6 THE COMPLETION v4-v10 (AeST embedding with the Route A kernel)
r = "A6"
c(r, "WB", "REDUCES", PRE, 921, "AQUAL — the framework's own quasi-static limit")
c(r, "A0", "INPUT ONLY", TC, 21, "TARGET relation, not a derivation.")
c(r, "NP", "NO PARTICLE", TC, 304, "What does not exist is a dark-matter *particle*")
c(r, "SS", "FAILS", TC, 16, "Solar-System EFE quadrupole 6.2×/6.8× (QUMOND) over the Cassini/Park ceiling")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "PASSES", TC, 26, "its fit to SPARC")
c(r, "LG", "PASSES", TC, 256, "M_dyn/M_lens = 1 exactly")
c(r, "GW", "PASSES", TC, 272, "c_T = 1 exact")
c(r, "CL", "NOT DECIDED", CL + "DEPENDENCY_MAP_2026-08-22.md", 366, "galaxy clusters (48% at R500")
c(r, "CM", "FAILS", TC, 10, "The single-field dark sector is EXCLUDED")
c(r, "HL", "NOT DECIDED", TC, 275, "negative in-window at trace charge")

# ---------------- A7 the generalised completion (v9 + aether c2, c4)
r = "A7"
c(r, "WB", "NOT EVALUATED", looked="THE_GENERALIZED_COMPLETION.md line 20 uses a different kernel G(y); no wide-binary number")
c(r, "A0", "INPUT ONLY", CL + "THE_GENERALIZED_COMPLETION.md", 45, "INPUT, honestly")
c(r, "NP", "NO PARTICLE", CL + "THE_GENERALIZED_COMPLETION.md", 54, "condensate")
c(r, "SS", "FAILS", CL + "GEN_AEST_PPN_VERDICT.md", 8, "fails preferred-frame PPN on the ENTIRE ghost-free locus")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "PASSES", CL + "THE_GENERALIZED_COMPLETION.md", 33, "PASS — SOLID")
c(r, "LG", "PASSES", CL + "THE_GENERALIZED_COMPLETION.md", 35, "Φ and Ψ derived independently")
c(r, "GW", "PASSES", CL + "THE_GENERALIZED_COMPLETION.md", 27, "c_T = 1 EXACTLY regardless of c₂, c₄")
c(r, "CL", "NOT EVALUATED", looked="no cluster line in THE_GENERALIZED_COMPLETION.md")
c(r, "CM", "FAILS", STD, 410, "single-field dark sector")
c(r, "HL", "NOT DECIDED", CL + "THE_GENERALIZED_COMPLETION.md", 39, "aether spin-0 at repair locus OWED")

# ---------------- A8 FC-AeST family (exact-exponential kernel; FC-FINAL with mu_10)
r = "A8"
c(r, "WB", "DOES NOT REDUCE", CL + "FC_AEST/STATUS.md", 193, "undershooting the registered DR4 band 1.16–1.23")
c(r, "A0", "INPUT ONLY", FC8 + "FROZEN_CANDIDATE.md", 11, "a₀ is a fundamental constant")
c(r, "NP", "NO PARTICLE", FC8 + "FROZEN_CANDIDATE.md", 37, "AeST Q-sector")
c(r, "SS", "FAILS", CL + "FC_AEST/STATUS.md", 110, "exact-exponential kernel is eliminated by Cassini")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT DECIDED", CL + "FC_AEST/STATUS.md", 143, "RAR 0.108→0.123/0.127 dex")
c(r, "LG", "PASSES", FC8 + "RESULTS.md", 17, "weak-field Φ=Ψ PASS")
c(r, "GW", "PASSES", FC8 + "RESULTS.md", 13, "PASS (derived, c_T=c, Q_T>0, N_T=2)")
c(r, "CL", "NOT EVALUATED", looked="no cluster line in FC_AEST/STATUS.md or fc8 RESULTS.md")
c(r, "CM", "NOT DECIDED", FC8 + "RESULTS.md", 19, "growth NOT-EXCLUDED")
c(r, "HL", "FAILS", FC8 + "FC_FINAL_finite_k_and_alpha2_SUMMARY.md", 39, "FAILED-inherited (J_10 does not cure)")

# ---------------- A9 York / CMC MOND
r = "A9"
c(r, "WB", "DOES NOT REDUCE", YK + "ESCREEN_Q2_VERDICT.md", 57, "Cassini-passing screen forces the registered gamma_v=1.2139 down to ~1.03–1.07")
c(r, "A0", "BUILT IN", YK + "YORK_CAUSAL_GATE_VERDICT.md", 6, "a0 = c|K|/Z")
c(r, "NP", "NO PARTICLE", YK + "YORK_CAUSAL_GATE_VERDICT.md", 30, "particle-dark-matter-free is achievable")
c(r, "SS", "FAILS", YK + "FINAL_VERDICT.md", 18, "G_eff = 2G, solar-system gravity doubled.")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT EVALUATED", looked="no SPARC line in theory_2026/york/FINAL_VERDICT.md")
c(r, "LG", "FAILS", YK + "GATE2_D_VERDICT.md", 37, "Lensing — FAIL")
c(r, "GW", "PASSES", YK + "FINAL_VERDICT.md", 20, "c_T²=1 exactly")
c(r, "CL", "NOT EVALUATED", looked="no cluster line in the York verdict files")
c(r, "CM", "NOT EVALUATED", looked="FINAL_VERDICT.md line 17 gives the background only")
c(r, "HL", "FAILS", YK + "YORK_CAUSAL_GATE_VERDICT.md", 12, "TEST 2 (causality): FAIL")

# ---------------- A10 MMG / 2-DOF constraint MOND
r = "A10"
c(r, "WB", "DOES NOT REDUCE", CL + "REFEREE_REPORT_FINAL.md", 15, "mu_n predicts gamma_v=1.0040/1.0001")
c(r, "A0", "INPUT ONLY", MMG, 30, "remain FITTED, never derived")
c(r, "NP", "NOT EVALUATED", looked="REFEREE_REPORT_FINAL.md line 15: a dust-like integration constant, not graded as a particle")
c(r, "SS", "FAILS", P2, 16, "γ_PPN = 0 exactly")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT DECIDED", MMG, 53, "SPARC RAR rms degrades 0.108 → 0.123/0.127 dex")
c(r, "LG", "FAILS", CL + "REFEREE_REPORT_FINAL.md", 12, "M24 KiDS lensing RAR Delta-chi2 = +403 to +498")
c(r, "GW", "NOT DECIDED", MMG, 39, "c_T = c, Q_T > 0")
c(r, "CL", "FAILS", CL + "REFEREE_REPORT_FINAL.md", 12, "cluster lensing shortfall doubles")
c(r, "CM", "NOT EVALUATED", looked="PAPER2 lines 29-30: the FLRW linear scalar sector is empty")
c(r, "HL", "FAILS", P2, 24, "Matter non-conservation at Newtonian order")

# ---------------- A11 nonlocal: Deffayet-Woodard kernels and CCNL-MOND
r = "A11"
c(r, "WB", "NOT EVALUATED", looked="audit_deffayet_woodard_nonlocal_2026.md and CCNL_MOND_CANDIDATE.md give no wide-binary number")
c(r, "A0", "INPUT ONLY", CL + "audit_deffayet_woodard_nonlocal_2026.md", 32, "a0 is a free scale; nothing forbids it")
c(r, "NP", "NO PARTICLE", CL + "candidate_ccnl_2026/CCNL_MOND_CANDIDATE.md", 38, "the dark energy, and the dust")
c(r, "SS", "NOT DECIDED", CL + "audit_deffayet_woodard_nonlocal_2026.md", 18, "NOT ADDRESSED")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "PASSES", CL + "audit_deffayet_woodard_nonlocal_2026.md", 15, "PASS but IMPOSED")
c(r, "LG", "NOT DECIDED", CL + "candidate_ccnl_2026/CCNL_MOND_CANDIDATE.md", 7, "the KiDS-1000 isolated rail at Δχ² ≥ +100")
c(r, "GW", "FAILS", CL + "candidate_ccnl_2026/NONLOCAL_KERNEL_LINEAR_INSTABILITY_VERDICT.md", 99, r"excess $2\times10^9$")
c(r, "CL", "NOT EVALUATED", looked="no cluster verdict line for the Deffayet-Woodard audit")
c(r, "CM", "NOT DECIDED", CL + "audit_deffayet_woodard_nonlocal_2026.md", 27, "ASSERTED")
c(r, "HL", "FAILS", STD, 409, "are unstable at linear in-in order")

# ---------------- A12 bimetric / BIMOND (record forms)
r = "A12"
c(r, "WB", "NOT EVALUATED", looked="no wide-binary number in CFG232_door13_bimond or WF2")
c(r, "A0", "INPUT ONLY", "campaign_fresh_gravity/CFG232_door13_bimond/README.md", 47, "not derived")
c(r, "NP", "NOT EVALUATED", looked="CFG232 and WF2 do not grade a particle")
c(r, "SS", "FAILS", "campaign_fresh_gravity/CFG232_door13_bimond/README.md", 49, "the bound")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "FAILS", CL + "bimetric_door/BIMETRIC_PRICE.md", 20, "HR-ghost-free ⇒ anti-MOND, no flat curves / BTFR.")
c(r, "LG", "FAILS", CL + "bimetric_secondfield/WF2_DERIVATIVE_BIMETRIC_GATE_REPORT_2026-09-09.md", 141, "MOND/slip incompatibility")
c(r, "GW", "NOT DECIDED", "campaign_fresh_gravity/CFG232_door13_bimond/README.md", 51, "UNDEFINED for the relative TT modes")
c(r, "CL", "NOT EVALUATED", looked="no cluster line in CFG232 or WF2")
c(r, "CM", "NOT DECIDED", "campaign_fresh_gravity/CFG232_door13_bimond/README.md", 43, "UNDEFINED")
c(r, "HL", "FAILS", CL + "bimetric_secondfield/WF2_DERIVATIVE_BIMETRIC_GATE_REPORT_2026-09-09.md", 151, "DEAD for the requested healthy MOND theory")

# ---------------- A13 modified inertia (MI) branch
r = "A13"
c(r, "WB", "DOES NOT REDUCE", PRE, 85, "1.0004–1.0006")
c(r, "A0", "INPUT ONLY", PRE, 893, "FITTED, NOT DERIVED")
c(r, "NP", "NO PARTICLE", STD, 1154, "no new particle")
c(r, "SS", "NOT DECIDED", PRE, 717, "suppresses the anomaly")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "PASSES", STD, 1195, "fit within 0.0084 dex")
c(r, "LG", "FAILS", PRE, 835, "21.2σ")
c(r, "GW", "NOT EVALUATED", looked="no tensor-speed line for the MI action in the prereg or STANDING section 2")
c(r, "CL", "FAILS", STD, 1400, "the cluster constraint transfer to a modified-inertia reading? It does")
c(r, "CM", "FAILS", STD, 1295, "reduced by a factor ~59, not closed")
c(r, "HL", "FAILS", STD, 1164, "Ostrogradsky-unstable")

# ---------------- A14 THE_ACTION 2026-09-05 (Arm B: clock + MOND scalar + coherence length)
r = "A14"
c(r, "WB", "DOES NOT REDUCE", PRE, 1229, "1.0000 ± 0.0025")
c(r, "A0", "INPUT ONLY", CL + "THE_ACTION_2026-09-05.md", 21, "provably underivable by this action")
c(r, "NP", "PARTICLE", CL + "THE_ACTION_2026-09-05.md", 123, "one species at the neutrino temperature")
c(r, "SS", "PASSES", PRE, 1212, "ξ ≥ 4.00 pc")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT DECIDED", CL + "THE_ACTION_2026-09-05.md", 61, "SPARC neither sees nor excludes the bump")
c(r, "LG", "PASSES", FI + "L24_LENSING.md", 47, "M_lens(<r) = M_dyn(<r) identically")
c(r, "GW", "PASSES", CL + "THE_ACTION_2026-09-05.md", 55, "tensor ω² = k² exactly")
c(r, "CL", "NOT DECIDED", STD, 378, "stands unexplained")
c(r, "CM", "FAILS", STD, 378, "the dark-sector no-go is complete on the action's own terms")
c(r, "HL", "FAILS", FI + "L33_SCALAR_CONE.md", 101, "D2 FAIL")

# ---------------- A15 C-H and C-H/K (astra G03 action; L340)
r = "A15"
c(r, "WB", "NOT EVALUATED", looked="SYN line 48 says wide binaries keep their EFE; no gamma_v number")
c(r, "A0", "INPUT ONLY", CL + "g03_covariant_action_2026/ACTION.md", 22, "is not imposed by the action")
c(r, "NP", "NOT EVALUATED", looked="the C-H family's dark sector is graded in other lanes (khronon dust, BSK3)")
c(r, "SS", "PASSES", STD, 323, "KM3 finds the Solar-System 1PN metric is GR's.")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "PASSES", SYN, 278, "Δχ² = −0.8 / +0.5 against ν_RAR")
c(r, "LG", "FAILS", STD, 335, "it passed every gate until cosmic shear, which it FAILS")
c(r, "GW", "NOT DECIDED", STD, 321, "early per switching shell")
c(r, "CL", "NOT DECIDED", STD, 353, "NOT PASSED")
c(r, "CM", "NOT DECIDED", STD, 331, "passes growth, KiDS and the forest together")
c(r, "HL", "NOT DECIDED", SYN, 293, "every scalar completion fails")

# ---------------- A16 settling model and Arm C (hierarchical ownership)
r = "A16"
c(r, "WB", "DOES NOT REDUCE", PRE, 1300, "(exactly Newtonian)")
c(r, "A0", "INPUT ONLY", PRE, 1286, "fitted")
c(r, "NP", "NO PARTICLE", WM, 5, "No dark-matter particle species is added.")
c(r, "SS", "PASSES", PRE, 1295, "below Cassini's quadrupole bound")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT DECIDED", PRE, 1318, "it passes 9 of 14 gates")
c(r, "LG", "NOT EVALUATED", looked="no lensing verdict for Arm C in Amendment 13")
c(r, "GW", "NOT EVALUATED", looked="a rule, not an action; no tensor sector")
c(r, "CL", "FAILS", WM, 49, "FAILS in clusters and groups")
c(r, "CM", "NOT DECIDED", WM, 52, "TENSION")
c(r, "HL", "NOT EVALUATED", looked="a rule, not an action")

# ---------------- A17 derivation chain (Amendment 14; DR4BR1 branch BS)
r = "A17"
c(r, "WB", "DOES NOT REDUCE", PRE, 1435, "1.0725 (canonical) / 1.0900 (alt)")
c(r, "A0", "BUILT IN", DC, 20, "TIED inside the action")
c(r, "NP", "NOT EVALUATED", looked="the chain's fluid is a field (ACTIONS_AND_NOGOS.md row FK1); no particle line")
c(r, "SS", "PASSES", DC, 79, "PPN gamma = 1 and alpha_3 = 0 (FP2)")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT EVALUATED", looked="no SPARC line in the derivation-chain README")
c(r, "LG", "FAILS", DC, 92, "KiDS with the web's external field FAILS for H_K1")
c(r, "GW", "PASSES", DC, 79, "c_T = 1")
c(r, "CL", "NOT EVALUATED", looked="no cluster verdict line in the derivation-chain README")
c(r, "CM", "NOT DECIDED", DC, 90, "UNDECIDED until the nonlinear phantom is computed")
c(r, "HL", "NOT DECIDED", DC, 63, "diverges logarithmically at the universal horizon")

# ---------------- A18 filtered QUMOND (KT16/17, CZ local and tidal rules)
r = "A18"
c(r, "WB", "DOES NOT REDUCE", "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/README.md", 1, "read the local rule as Newton")
c(r, "A0", "INPUT ONLY", "claude_goal_2026_11_03/CZ2_filter_regrade_newtonian_efe/README.md", 3, "held fixed")
c(r, "NP", "NO PARTICLE", "claude_goal_2026_11_03/CZ2_filter_regrade_newtonian_efe/README.md", 3, "No cold component, no particle.")
c(r, "SS", "FAILS", "claude_goal_2026_11_03/CZ5_local_rule_3d_regrade/README.md", 1, "fails Cassini (13.3x canonical, 18.1x alt)")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT EVALUATED", looked="KT17 README line 1 lists SPARC as owed")
c(r, "LG", "NOT EVALUATED", looked="KT17 README line 1 lists lensing as owed")
c(r, "GW", "NOT EVALUATED", looked="no action, no tensor sector (AX1 AUDIT section 4)")
c(r, "CL", "NOT EVALUATED", looked="KT17 README line 1 lists clusters as owed")
c(r, "CM", "NOT EVALUATED", looked="no action")
c(r, "HL", "NOT EVALUATED", looked="no action")

# ---------------- A19 route E (cold sector; retired 2026-11-01)
r = "A19"
c(r, "WB", "DOES NOT REDUCE", "rebuild_2026_10_22/GD1_route_e_mw_dr4/README.md", 75, "Newtonian by construction")
c(r, "A0", "EXCLUDED", "rebuild_2026_10_22/EM1_emergent_dust_law/README.md", 1, "into a coincidence")
c(r, "NP", "NO PARTICLE", "rebuild_2026_10_22/CLOSURE_TABLE_2026-11-01_DRAFT.md", 3, "never a particle")
c(r, "SS", "NOT EVALUATED", looked="EW1 matrix row R12: UNGRADED")
c(r, "MW", "NOT EVALUATED", looked=NE_MW + "; GD1's earlier FAIL is not a DR4 scorer row")
c(r, "RC", "NOT DECIDED", EW1, 13, "MIXED: FG1 C1 S PASS, C2 S FAIL")
c(r, "LG", "FAILS", EW1, 13, "FAIL: KiDS isolated Ln FAIL all four candidates")
c(r, "GW", "NOT EVALUATED", looked="EW1 matrix row R12: UNGRADED")
c(r, "CL", "FAILS", "rebuild_2026_10_22/CLOSURE_TABLE_2026-11-01_DRAFT.md", 26, "FAIL on measured gas")
c(r, "CM", "NOT DECIDED", "rebuild_2026_10_22/CLOSURE_TABLE_2026-11-01_DRAFT.md", 40, "Window, not a pass.")
c(r, "HL", "NOT EVALUATED", looked="EW1 matrix row R12: UNGRADED")

# ---------------- A20 tidal-khronon (Gen-1, Gen-2)
r = "A20"
c(r, "WB", "NOT EVALUATED", looked="no wide-binary line in FIRST_PRINCIPLES_VERDICT.md")
c(r, "A0", "INPUT ONLY", "qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md", 22, "No. Input.")
c(r, "NP", "NOT EVALUATED", looked="FIRST_PRINCIPLES_VERDICT.md line 22: the action supplies no dark energy of its own")
c(r, "SS", "NOT DECIDED", "qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md", 39, "healthy, but with the full DHF/Cassini tension of AQUAL mu_1.")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "PASSES", "qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md", 15, "v^4 = G M a0 exact")
c(r, "LG", "NOT EVALUATED", looked="no lensing line in FIRST_PRINCIPLES_VERDICT.md")
c(r, "GW", "FAILS", "qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md", 37, "Excluded by ~29 orders of magnitude.")
c(r, "CL", "NOT EVALUATED", looked="no cluster line")
c(r, "CM", "NOT EVALUATED", looked="no CMB line")
c(r, "HL", "PASSES", "qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md", 18, "gradient-stable at every finite X")

# ---------------- A21 particle families (Path A dark medium; QX28; HF1/HC1; nuHDM) -- listed, not candidates
r = "A21"
c(r, "WB", "NOT EVALUATED", looked="no wide-binary line in particle_path_a/, QX28, HC1, EW4")
c(r, "A0", "INPUT ONLY", "particle_path_a/PA1_phonon_sector_triage/RESULT.md", 20, "holds only if a constant is set to make it hold")
c(r, "NP", "PARTICLE", "particle_path_a/README.md", 1, "the no-particle rule is lifted here only")
c(r, "SS", "NOT DECIDED", EW1, 17, "FAIL: inherited AQUAL Q2")
c(r, "MW", "NOT EVALUATED", looked=NE_MW)
c(r, "RC", "NOT DECIDED", EW1, 19, "PASS: Z +0.012 / -0.018")
c(r, "LG", "NOT DECIDED", EW1, 17, "PASS: KiDS calibration")
c(r, "GW", "NOT DECIDED", EW1, 19, "PASS: as v3s")
c(r, "CL", "FAILS", EW1, 19, "FAIL: +0.392 / +0.360 [HC1]")
c(r, "CM", "FAILS", "particle_path_a/PA2_local_phase_rule/RESULT.md", 19, "FAILS")
c(r, "HL", "NOT DECIDED", "particle_path_a/PA1_phonon_sector_triage/RESULT.md", 17, "clears only if u and k are chosen")

json.dump({"pinned_commit": PINNED, "cells": A}, open(os.path.join(HERE, "evidence_A.json"), "w"), indent=1,
          ensure_ascii=False)
print("evidence_A.json:", len(A), "cells")


# =====================================================================================================================
# TABLE B (literature). quote = text in the look-up record (a paraphrase of the source where the look-up says so).
B = []
L1 = "lookups/lit_L1_aqual_teves_bimond.md"
L2 = "lookups/lit_L2_aest_khronon_aether.md"
L3 = "lookups/lit_L3_kernel_constraints.md"


def b(row, col, word, ref, ref_id, loc, grade, lookup, quote):
    B.append({"table": "B", "row": row, "col": col, "word": word, "ref": ref, "ref_id": ref_id, "loc": loc,
              "grade": grade, "lookup": lookup, "quote": quote})


def bne(row, col, lookup, why):
    B.append({"table": "B", "row": row, "col": col, "word": "NOT EVALUATED", "ref": "none found", "ref_id": "",
              "loc": why, "grade": "-", "lookup": lookup, "quote": ""})


r = "B1"   # AQUAL / RAQUAL
b(r, "WB", "REDUCES ONLY BY CHOICE", "Famaey & McGaugh 2012, Living Rev. Rel.", "1112.3960", "sec. 6.2-6.3", "F", L1, 'near the Sun the Galactic field is about 1.5 a0, which raises effective G by up to about 50% in wide binaries')
b(r, "A0", "INPUT ONLY", "Milgrom 2022", "2208.10882", "Intro Eq. 1", "F", L1, 'is called a numerical coincidence, not derived')
b(r, "NP", "PARTICLE", "Famaey & McGaugh 2012", "1112.3960", "sec. 6.6.4", "F", L1, 'residual cluster mass is about ×2; if neutrinos, m ≈ 2 eV')
b(r, "SS", "NOT DECIDED", "Hees et al. 2016; Desmond, Hees & Famaey 2024", "1510.01369", "Table 2; Table 1", "F", L1, 'For the kernel nu: FAILS Q2')
bne(r, "MW", L1, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "PASSES", "Famaey et al. 2007, PRD 75, 063002", "astro-ph/0611132", "sec. II", "F", L1, 'the simple mu fits rotation curves as well as the standard mu (χ² ratio 0.98 ± 0.24)')
b(r, "LG", "FAILS", "Bekenstein 2004 (RAQUAL)", "astro-ph/0403694", "sec. II.C.1", "F", L1, 'relativistic AQUAL misdescribes light deflection where GR needs dark matter and is empirically falsified')
bne(r, "GW", L1, "no RAQUAL-specific GW170817 calculation found")
b(r, "CL", "FAILS", "Famaey & McGaugh 2012; Angus et al. 2007", "1112.3960", "sec. 6.6.4", "F", L1, 'clusters keep a residual missing mass of about ×2')
bne(r, "CM", L1, "none found")
b(r, "HL", "NOT DECIDED", "Bekenstein 2004 vs Famaey & McGaugh 2012", "astro-ph/0403694", "sec. I vs sec. 7.1", "F", L1, 'RAQUAL is acausal, with superluminal scalar waves in the MOND regime')

r = "B2"   # TeVeS
b(r, "WB", "DOES NOT REDUCE", "Bekenstein 2004", "astro-ph/0403694", "sec. IV.A Eqs. 53, 57", "F", L1, 'The EFE of the two-field sum was not computed in anything read')
b(r, "A0", "INPUT ONLY", "Bekenstein 2004", "astro-ph/0403694", "Eq. 62", "F", L1, 'is put in by hand, with no dynamical link to H0 or Λ')
b(r, "NP", "PARTICLE", "Skordis et al. 2006, PRL 96, 011301", "astro-ph/0505519", "text after Figs. 2, 4", "F", L1, 'three neutrinos of about 2 eV resolve the mismatch')
b(r, "SS", "NOT DECIDED", "Bekenstein 2004; Sagi 2009; Sanders 2006", "0905.4001", "Eqs. 97-98; sec. III", "F", L1, "Bekenstein's own free function strongly violates the inner-Solar-System inverse-square limits")
bne(r, "MW", L1, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "PASSES", "Famaey et al. 2007; Zhao & Famaey 2006", "astro-ph/0611132", "sec. II-III", "F", L1, 'other free functions reproduce MOND fits')
b(r, "LG", "PASSES", "Bekenstein 2004", "astro-ph/0403694", "sec. VI.A-B", "F", L1, 'the same potential governs dynamics and lensing')
b(r, "GW", "FAILS", "Boran, Desai, Kahya & Woodard 2018, PRD 97, 041501", "1710.06168", "sec. V", "F", L1, 'the Shapiro delay is about 400 ± 90 days against the observed 1.7 s')
b(r, "CL", "FAILS", "Feix et al. 2008; Skordis 2009", "0707.0790", "abstract; sec. 5.4", "A", L1, 'TeVeS cannot explain the Bullet cluster weak-lensing map without an additional dark component')
b(r, "CM", "NOT DECIDED", "Skordis et al. 2006; Skordis 2009; Dodelson & Liguori 2006", "astro-ph/0505519", "Figs. 2, 4", "F", L1, 'the CMB fits with 3×2 eV ν')
b(r, "HL", "FAILS", "Seifert 2007, PRD 76, 064002; Contaldi, Wiseman & Withers 2008", "gr-qc/0703060", "sec. V.C-D", "F", L1, 'Newtonian (stellar) solutions are unstable for 0 < K < 2')

r = "B3"   # BIMOND
b(r, "WB", "REDUCES ONLY BY CHOICE", "Milgrom 2009, PRD 80, 123536", "0912.0790", "sec. III Eq. 54", "F", L1, 'the β = 1, α = −1 version gives the QUMOND formulation')
b(r, "A0", "INPUT ONLY", "Milgrom 2009", "0912.0790", "sec. VI Eq. 87, fn 21", "F", L1, 'is called a plausibility, not a corollary')
b(r, "NP", "NOT EVALUATED", "Milgrom 2009; Clifton & Zlosnik 2010", "0912.0790", "sec. VI", "F", L1, 'there is no specific BIMOND cosmology yet')
b(r, "SS", "NOT DECIDED", "Milgrom 2009; Hees et al. 2016", "0912.0790", "sec. II.A, VII", "F", L1, 'the GR limit is asserted to meet Solar System and binary-pulsar constraints')
bne(r, "MW", L1, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "PASSES", "Famaey & McGaugh 2012 sec. 7.8 with Desmond et al. 2024", "1112.3960", "sec. 7.8", "S", L1, 'PASSES (inherited from QUMOND)')
b(r, "LG", "PASSES", "Milgrom 2009", "0912.0790", "abstract, sec. V", "F", L1, 'the potential that moves massive particles also sets lensing, as in GR')
b(r, "GW", "NOT DECIDED", "Chesler & Loeb 2017; Milgrom 2013", "1704.05116", "Eq. 22; sec. V-VI", "F", L1, 'so the theory is not acceptable in its present form')
bne(r, "CL", L1, "Milgrom 2009 sec. VI: not computed")
bne(r, "CM", L1, "Milgrom 2009 sec. VI; Milgrom 2022 sec. V: not computed")
b(r, "HL", "NOT DECIDED", "Milgrom 2009; Milgrom 2022", "0912.0790", "sec. II.A", "F", L1, 'the Cauchy problem needs checking')

r = "B4"   # nonlocal metric MOND (Deffayet, Esposito-Farese, Woodard)
b(r, "WB", "NOT EVALUATED", "Deffayet, Esposito-Farese & Woodard 2011; Deffayet & Woodard 2025", "1106.4984", "sec. V Eq. 12", "F", L1, 'the weak-field limit is derived only for static, spherical, isolated sources')
b(r, "A0", "INPUT ONLY", "DEW 2011; DEW 2014", "1106.4984", "Eq. 1; sec. IV Eq. 59", "F", L1, 'is an input')
b(r, "NP", "NO PARTICLE", "Deffayet & Woodard 2025; 2024", "2512.10513", "sec. 2.2", "F", L1, "the model recovers dark matter's cosmological successes without a particle, by nonlocality")
b(r, "SS", "NOT EVALUATED", "DEW 2011", "1106.4984", "sec. V", "F", L1, 'no PPN or pulsar calculation')
bne(r, "MW", L1, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "NOT EVALUATED", "DEW 2011; DEW 2014", "1106.4984", "Eq. 12", "F", L1, 'only the BTFR asymptote is built in')
b(r, "LG", "PASSES", "DEW 2011; Deffayet & Woodard 2025", "1106.4984", "sec. II, V", "F", L1, 'k = 1 reproduces GR-plus-halo weak lensing')
b(r, "GW", "NOT DECIDED", "Boran et al. 2018 (same group, asserted)", "1710.06168", "sec. V", "F", L1, 'no explicit c_T calculation found')
bne(r, "CL", L1, "Deffayet & Woodard 2025 sec. 5: not computed")
b(r, "CM", "NOT DECIDED", "Kim et al. 2016; Tan & Woodard 2018; Deffayet & Woodard 2024", "1608.07858", "abstracts", "A", L1, "the 2014 model's MOND enhancement is insufficient for baryon-driven structure formation")
b(r, "HL", "NOT DECIDED", "DEW 2011; DEW 2014", "1106.4984", "sec. VI", "F", L1, 'ghosts are avoided only by zero initial conditions on the auxiliary fields')

r = "B5"   # AeST
b(r, "WB", "REDUCES ONLY BY CHOICE", "Mistele 2024, PRD 110, 024062", "2305.07742", "sec. IV.1 eq. 25, sec. VII, Fig. 3", "F", L2, 'The quasi-static limit is one-field AQUAL for m× → ∞ and a two-field MOND for m× → 0')
b(r, "A0", "INPUT ONLY", "Skordis & Zlosnik 2021, PRL 127, 161302", "2007.00082", "Phenomenological requirements; Discussion", "F", L2, 'as an order of magnitude only')
b(r, "NP", "NO PARTICLE", "Skordis & Zlosnik 2021", "2007.00082", "eqs. 3-4", "F", L2, 'comes from a shift-symmetric scalar, described as the low-energy limit of ghost condensation')
b(r, "SS", "NOT EVALUATED", "Skordis & Zlosnik 2021", "2007.00082", "requirements only", "F", L2, 'no AeST PPN, α1/α2 or Q2 paper was found')
bne(r, "MW", L2, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "PASSES", "Mistele 2024", "2305.07742", "sec. VI/IX", "F", L2, 'The value of m× makes almost no difference to radial or vertical accelerations in galaxies')
b(r, "LG", "NOT DECIDED", "Mistele, McGaugh & Hossenfelder 2023, A&A 676, A100", "2301.03499", "sec. 4-5, Table 1", "F", L2, 'giving tension with the data, but the model is not ruled out')
b(r, "GW", "PASSES", "Skordis & Zlosnik 2021", "2007.00082", "construction", "F", L2, 'The tensor speed equals c in all situations, and the tensor action is as in GR')
b(r, "CL", "NOT DECIDED", "Durakovic & Skordis", "2312.00889", "abstract", "F", L2, 'Bullet cluster: no AeST calculation found')
b(r, "CM", "PASSES", "Skordis & Zlosnik 2021", "2007.00082", "Figs. 1-2", "F", L2, 'Consistent with Planck for a range of parameters, though the MOND curves deviate by up to about 14 % for some models')
b(r, "HL", "NOT DECIDED", "Skordis & Zlosnik 2022 (Minkowski stability); 2021", "2109.13287", "abstract", "A", L2, 'A non-propagating mode grows linearly in time and may have an unbounded Hamiltonian for momenta below about μ')

r = "B6"   # khronon MOND, Blanchet & Marsat
b(r, "WB", "DOES NOT REDUCE", "Flanagan 2023", "2302.14846", "sec. III.2, V", "F", L2, 'names binary star systems: the khronon perturbation is nonzero there')
b(r, "A0", "INPUT ONLY", "Blanchet & Marsat 2011, PRD 84, 044056", "1107.5264", "eqs. 4.9-4.11", "F", L2, 'The authors call this a numerical coincidence, and a0 stays a new constant')
bne(r, "NP", L2, "Blanchet & Marsat 2011: not addressed")
b(r, "SS", "PASSES", "Blanchet & Marsat 2012 summary", "1205.0400", "sec. 4.5", "F", L2, "MOND effects inside Neptune's orbit are at most about 1e-12 to 1e-15")
bne(r, "MW", L2, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "NOT DECIDED", "Bonetti & Barausse 2015 vs Flanagan 2023", "1502.05554", "sec. IV fn. 7; sec. III.2", "F", L2, 'the low-acceleration 1PN dynamics is strongly coupled')
bne(r, "LG", L2, "phi = psi stated (BM12 sec. 4.4), no lensing test")
b(r, "GW", "PASSES", "Bonetti & Barausse 2015 eq. 13 at beta = 0, with Gumrukcuoglu, Saravani & Sotiriou 2018", "1502.05554", "eq. 13; eq. 14", "F", L2, 'and BM has β = 0 (BB15), so c_t = c')
bne(r, "CL", L2, "Flanagan 2023 sec. I: not computed")
bne(r, "CM", L2, "Blanchet & Marsat 2011, 2012: not computed")
b(r, "HL", "NOT DECIDED", "Flanagan 2023", "2302.14846", "sec. IV-V", "F", L2, 'Instabilities arise about Minkowski')

r = "B7"   # Horava-MOND (Sanders 2011; Bonetti & Barausse 2015)
b(r, "WB", "REDUCES ONLY BY CHOICE", "Sanders 2011, PRD 84, 084024", "1105.3910", "eq. 18", "F", L2, 'Sanders calls it the Bekenstein-Milgrom equation')
b(r, "A0", "INPUT ONLY", "Sanders 2011", "1105.3910", "sec. III-IV", "F", L2, 'is presented as the natural scale of any cosmological term (∼H0²), as an estimate only')
bne(r, "NP", L2, "Sanders 2011 sec. IV: not addressed")
b(r, "SS", "PASSES", "Sanders 2011; Bonetti & Barausse 2015", "1105.3910", "eqs. 21-22; BB15 eq. 73", "F", L2, 'gives α2 ≈ −7e-16')
bne(r, "MW", L2, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "PASSES", "Bonetti & Barausse 2015", "1502.05554", "parameter region", "F", L2, 'keeps 1PN terms from spoiling rotation curves and the Tully-Fisher and Faber-Jackson relations')
bne(r, "LG", L2, "Sanders 2011: not computed")
b(r, "GW", "NOT DECIDED", "Sanders 2011; Bonetti & Barausse 2015 with GSS18", "1105.3910", "GSS18 bound", "F", L2, 'BB15 allows β ≠ 0, while GSS18 require')
bne(r, "CL", L2, "Sanders 2011: not computed")
bne(r, "CM", L2, "Sanders 2011: not computed")
b(r, "HL", "NOT DECIDED", "Sanders 2011; Bonetti & Barausse 2015", "1502.05554", "sec. IV", "F", L2, 'BB15 require c_s² > 0 to avoid gradient instabilities')

r = "B8"   # relativistic khronon theory, Blanchet & Skordis 2024
b(r, "WB", "NOT EVALUATED", "Blanchet & Skordis 2024, JCAP 11 (2024) 040", "2404.06584", "sec. 3.2.5, 3.2.7 eq. 35", "F", L2, 'The external-field effect, wide binaries and binary stars at low acceleration do not appear in the text read')
b(r, "A0", "INPUT ONLY", "Blanchet & Skordis 2024", "2404.06584", "sec. 7", "F", L2, 'but a0 is not derived; it is used as 1.2e-10 m/s²')
b(r, "NP", "NO PARTICLE", "Blanchet & Skordis 2024", "2404.06584", "whole paper", "F", L2, 'behaves as a generalised dark-matter fluid')
b(r, "SS", "PASSES", "Blanchet & Skordis 2024", "2404.06584", "sec. 6.1-6.2, eqs. 123-124", "F", L2, 'viable in the Solar System and for binary pulsars')
bne(r, "MW", L2, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "PASSES", "Blanchet & Skordis 2024", "2404.06584", "sec. 7", "F", L2, 'Recovers MOND at galactic scales in the weak-acceleration regime (stationary systems)')
bne(r, "LG", L2, "phi = psi stated (BS25 sec. 3), no lensing test")
b(r, "GW", "PASSES", "Blanchet & Skordis 2024", "2404.06584", "sec. 6.2", "F", L2, 'β = 0 is set so that GWs travel at c; the tensor modes are luminal')
bne(r, "CL", L2, "Blanchet & Skordis 2024: not computed")
b(r, "CM", "NOT DECIDED", "Blanchet & Skordis 2024", "2404.06584", "abstract vs body", "F", L2, 'the body leaves a proper comparison with data for future work')
b(r, "HL", "NOT DECIDED", "Blanchet & Skordis 2024", "2404.06584", "sec. 5, 7", "F", L2, 'The naive strong-coupling scale is about meV')

r = "B9"   # generalised Einstein-aether MOND
b(r, "WB", "REDUCES ONLY BY CHOICE", "Zlosnik, Ferreira & Starkman 2007, PRD 75, 044017", "astro-ph/0607411", "sec. III eq. 12", "F", L2, 'which ZFS07 identify with the Bekenstein-Milgrom form')
b(r, "A0", "INPUT ONLY", "ZFS 2007; Zuntz et al. 2010", "1002.0849", "app. A", "F", L2, 'find the MOND branch cannot produce late-time acceleration')
b(r, "NP", "NOT EVALUATED", "Zuntz et al. 2010, PRD 81, 104015", "1002.0849", "sec. IV.D", "F", L2, 'the field-only DM regime FAILS the CMB')
b(r, "SS", "PASSES", "Bonvin et al. 2008, PRD 77, 024037", "0707.3519", "sec. III-B", "F", L2, 'c3 = −c1 agrees with observations')
bne(r, "MW", L2, "no published score against the Gaia DR4 curve of 2026-12-02")
b(r, "RC", "PASSES", "ZFS 2007; Halle, Zhao & Li 2008", "astro-ph/0607411", "sec. III", "F", L2, 'some models fit rotation curves as well as MOND')
bne(r, "LG", L2, "ZFS 2007: not computed")
b(r, "GW", "PASSES", "Trinh et al. 2019, PRD 99, 043515, with ZFS 2007 sec. VI", "1811.07805", "eq. 35", "F", L2, 'ZFS07 Sec. VI takes c1 = −c3 (so c13 = 0)')
bne(r, "CL", L2, "not computed")
b(r, "CM", "FAILS", "Zuntz et al. 2010", "1002.0849", "sec. IV.D", "F", L2, 'no parameter set fitting WMAP')
b(r, "HL", "NOT DECIDED", "ZFS 2007", "astro-ph/0607411", "sec. IV", "F", L2, 'First indications are healthy, but each ℱ needs its own analysis')

r = "B10"  # Arm A's kernel in the quasi-static limit, theory-independent
b(r, "WB", "REDUCES", "Banik et al. 2024, MNRAS 527, 4573", "2311.03436", "Table 4", "F", L3, 'eta = 1.351 in AQUAL and 1.369 in QUMOND (Banik et al. 2024, Table 4)')
b(r, "A0", "INPUT ONLY", "Q4 of the kernel look-up (TeVeS, AeST, khronon, BIMOND, DEW read)", "Q4 answer", "Q4", "F", L3, 'No published relativistic MOND field theory was found that derives a0 from H0, Lambda or the critical density')
bne(r, "NP", L3, "a force law; no particle content")
b(r, "SS", "FAILS", "Hees, Famaey, Angus & Gentile 2016, MNRAS 455, 449; Desmond, Hees & Famaey 2024; Park et al. 2026", "1510.01369", "Table 2; Table 1; sec. IV.2.1", "F", L3, 'Not bold, so outside the 1-sigma Cassini range')
bne(r, "MW", L3, "no published score against the Gaia DR4 curve of 2026-12-02")
bne(r, "RC", L3, "not part of the kernel-level look-up; the record's SPARC rows are in table A")
bne(r, "LG", L3, "a force law defines no light bending")
bne(r, "GW", L3, "a force law has no tensor sector")
bne(r, "CL", L3, "not part of the kernel-level look-up")
bne(r, "CM", L3, "not part of the kernel-level look-up")
bne(r, "HL", L3, "not part of the kernel-level look-up")

json.dump({"cells": B}, open(os.path.join(HERE, "evidence_B.json"), "w"), indent=1, ensure_ascii=False)
print("evidence_B.json:", len(B), "cells")
