# ARA1 — INVENTORY: relativistic completions whose wide-binary limit is the registered Arm A kernel

> **The Gaia DR4 wide-binary fit carried NO registered label when this was written.** The registered primary fit of 2026-12-02 (statistical error only; DOI 10.5281/zenodo.24760341) has no sigma_sys(b), no seed label, no NSS-off rung, no R result and no label on either footing. No cell below scores any theory against it. kappa = 1/2 FITTED; the share 5.41 FITTED; footings never pooled; rule 6 stays ADOPTED; this inventory adopts nothing.

Criteria: `FROZEN_CRITERIA.md` (commit 0503044938). Record cells cite `path:line` at the pinned commit **8231835034** (read with `git show`); literature cells cite a reference and the look-up record in `lookups/` that holds its text. Every cell is checked by `ara1_check.py` (quote on its cited line or in its look-up record; word allowed for its column; word not contradicted by its quote; this file equal to the evidence files). Built by `ara1_build.py` from `rows.json`, `evidence_A.json` and `evidence_B.json`; do not edit the tables by hand.

**Arm A's kernel** (Amendment 10): one-field AQUAL with the Galactic external field, nu(y) = 1/(1 - exp(-sqrt y)), a0 = 9.36e-11 (canonical) / 1.13e-10 m/s^2 (alt), g_ext = 1.778e-10 m/s^2, no coherence length. Its registered band: gamma_v 1.1614-1.1814 canonical, 1.1917-1.2267 alt.

**Columns.** WB: does the wide-binary limit reduce to Arm A's kernel (REDUCES / REDUCES ONLY BY CHOICE / DOES NOT REDUCE / NOT EVALUATED). A0: a0 = kappa c sqrt(G rho) BUILT IN / INPUT ONLY / EXCLUDED. NP: NO PARTICLE / PARTICLE. SS Solar System; MW the Gaia DR4 Milky Way curve through the registered scorers only; RC rotation curves and RAR; LG lensing; GW gravitational-wave speed; CL clusters; CM CMB-era; HL health: PASSES / FAILS / NOT DECIDED / NOT EVALUATED. Literature cells are PROVISIONAL (read through a fetch tool, not in full by a person); their text is the look-up record's, which may paraphrase the source.


## Table A — actions and field equations already in the record

| id | candidate | WB | A0 | NP | SS | MW | RC | LG | GW | CL | CM | HL |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A1 | Arm A's kernel itself: one-field AQUAL-EFE, nu = 1/(1 - exp(-sqrt y)), no length (Amendment 10; a field equation, no action) | REDUCES | INPUT ONLY | NO PARTICLE | FAILS | NOT EVALUATED | NOT DECIDED | NOT EVALUATED | NOT EVALUATED | FAILS | NOT EVALUATED | PASSES |
| A2 | The bare law of form B, unscreened: AQUAL with mu = x/(1+x) (v3 / v3s at Lstar -> 0; form A; readings E2, CW1, DR4BR1 BL) | DOES NOT REDUCE | INPUT ONLY | NO PARTICLE | FAILS | NOT EVALUATED | PASSES | NOT DECIDED | NOT EVALUATED | FAILS | FAILS | NOT EVALUATED |
| A3 | v3 -> v3s -> v3s with the Pi^6 blend (the law's adopted action; screened by Lstar >= 21.7 / 22.9 pc) | DOES NOT REDUCE | INPUT ONLY | NO PARTICLE | PASSES | NOT EVALUATED | PASSES | PASSES | PASSES | FAILS | FAILS | NOT DECIDED |
| A4 | Form B (rules 1-6; PAPER72; the bounded closure statement BCS1) | DOES NOT REDUCE | INPUT ONLY | NO PARTICLE | PASSES | NOT DECIDED | PASSES | FAILS | NOT EVALUATED | FAILS | PASSES | NOT DECIDED |
| A5 | Form B family, joint members (NOGO1 setting; JCL1 doors TDK1, MSE1, KRR1, FLH1, AEK1, OUT1, TCM1, CKC1; SLP1; NEON01-07) | NOT EVALUATED | INPUT ONLY | NO PARTICLE | NOT DECIDED | NOT EVALUATED | NOT EVALUATED | FAILS | NOT DECIDED | NOT EVALUATED | FAILS | FAILS |
| A6 | THE COMPLETION v4-v10 (AeST embedding carrying the Route A kernel) | REDUCES | INPUT ONLY | NO PARTICLE | FAILS | NOT EVALUATED | PASSES | PASSES | PASSES | NOT DECIDED | FAILS | NOT DECIDED |
| A7 | The generalised completion (v9 plus the aether couplings c2, c4) | NOT EVALUATED | INPUT ONLY | NO PARTICLE | FAILS | NOT EVALUATED | PASSES | PASSES | PASSES | NOT EVALUATED | FAILS | NOT DECIDED |
| A8 | FC-AeST family (exact-exponential kernel; FC-FINAL with the sharp mu_10) | DOES NOT REDUCE | INPUT ONLY | NO PARTICLE | FAILS | NOT EVALUATED | NOT DECIDED | PASSES | PASSES | NOT EVALUATED | NOT DECIDED | FAILS |
| A9 | York / CMC MOND (khronometric with a global York time) | DOES NOT REDUCE | BUILT IN | NO PARTICLE | FAILS | NOT EVALUATED | NOT EVALUATED | FAILS | PASSES | NOT EVALUATED | NOT EVALUATED | FAILS |
| A10 | MMG / 2-DOF constraint MOND (PAPER2) | DOES NOT REDUCE | INPUT ONLY | NOT EVALUATED | FAILS | NOT EVALUATED | NOT DECIDED | FAILS | NOT DECIDED | FAILS | NOT EVALUATED | FAILS |
| A11 | Nonlocal: Deffayet-Woodard kernels and CCNL-MOND | NOT EVALUATED | INPUT ONLY | NO PARTICLE | NOT DECIDED | NOT EVALUATED | PASSES | NOT DECIDED | FAILS | NOT EVALUATED | NOT DECIDED | FAILS |
| A12 | Bimetric / BIMOND as written in the record (CFG232 door 13; WF2 derivative bimetric) | NOT EVALUATED | INPUT ONLY | NOT EVALUATED | FAILS | NOT EVALUATED | FAILS | FAILS | NOT DECIDED | NOT EVALUATED | NOT DECIDED | FAILS |
| A13 | Modified inertia (MI) branch (the published MI action and its gated wide-binary branch) | DOES NOT REDUCE | INPUT ONLY | NO PARTICLE | NOT DECIDED | NOT EVALUATED | PASSES | FAILS | NOT EVALUATED | FAILS | FAILS | FAILS |
| A14 | THE_ACTION 2026-09-05 (Arm B: khronometric clock, MOND scalar, coherence length xi) | DOES NOT REDUCE | INPUT ONLY | PARTICLE | PASSES | NOT EVALUATED | NOT DECIDED | PASSES | PASSES | NOT DECIDED | FAILS | FAILS |
| A15 | C-H and C-H/K (the G03 covariant action; L340) | NOT EVALUATED | INPUT ONLY | NOT EVALUATED | PASSES | NOT EVALUATED | PASSES | FAILS | NOT DECIDED | NOT DECIDED | NOT DECIDED | NOT DECIDED |
| A16 | Settling model and Arm C (hierarchical ownership; rules, not actions) | DOES NOT REDUCE | INPUT ONLY | NO PARTICLE | PASSES | NOT EVALUATED | NOT DECIDED | NOT EVALUATED | NOT EVALUATED | FAILS | NOT DECIDED | NOT EVALUATED |
| A17 | Derivation chain (Amendment 14; DR4BR1 branch BS) | DOES NOT REDUCE | BUILT IN | NOT EVALUATED | PASSES | NOT EVALUATED | NOT EVALUATED | FAILS | PASSES | NOT EVALUATED | NOT DECIDED | NOT DECIDED |
| A18 | Filtered QUMOND rules (KT16/17; CZ local and tidal rules; field equations with no action) | DOES NOT REDUCE | INPUT ONLY | NO PARTICLE | FAILS | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED |
| A19 | Route E (cold sector; retired 2026-11-01) | DOES NOT REDUCE | EXCLUDED | NO PARTICLE | NOT EVALUATED | NOT EVALUATED | NOT DECIDED | FAILS | NOT EVALUATED | FAILS | NOT DECIDED | NOT EVALUATED |
| A20 | Tidal-khronon (Gen-1; Gen-2 repair) | NOT EVALUATED | INPUT ONLY | NOT EVALUATED | NOT DECIDED | NOT EVALUATED | PASSES | NOT EVALUATED | FAILS | NOT EVALUATED | NOT EVALUATED | PASSES |
| A21 | Particle families (Path A dark medium, quarantined; QX28; HF1/HC1; nuHDM): listed, not candidates | NOT EVALUATED | INPUT ONLY | PARTICLE | NOT DECIDED | NOT EVALUATED | NOT DECIDED | NOT DECIDED | NOT DECIDED | FAILS | FAILS | NOT DECIDED |

### A1 — Arm A's kernel itself: one-field AQUAL-EFE, nu = 1/(1 - exp(-sqrt y)), no length (Amendment 10; a field equation, no action)

Defined in `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` Amendment 10 (line 900) and coded in `aqual_efe_full_solve_2026.py` (`def nu`).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | REDUCES | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1093` | "nonlinear AQUAL-EFE solve of the frozen kernel taken as modified gravity with no coherence" |
| A0 | INPUT ONLY | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1067` | "FITTED, NOT DERIVED." |
| NP | NO PARTICLE | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1093` | "taken as modified gravity with no coherence" |
| SS | FAILS | `hunt_2026/f24_aqual_quadrupole_rar_kernel.out:8` | "= 7.70x ceiling, 21.4 sigma above Park central" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT DECIDED | `STANDING.md:388` | "SPARC discs prefer the spherical algebraic relation" |
| LG | NOT EVALUATED | looked: a non-relativistic field equation defines no light bending (AX1 AUDIT.md line 33); no record line scores its lensing | "" |
| GW | NOT EVALUATED | looked: non-relativistic; CT2_REPORT.md line 75: GW speed not defined for the law | "" |
| CL | FAILS | `STANDING.md:355` | "The kernel leaves 1.65–2.0× the baryons at R500 on real X-COP." |
| CM | NOT EVALUATED | looked: no CMB-era row for the bare kernel without a cold component in the Amendment 10 lane | "" |
| HL | PASSES | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:720` | "elliptic, ghost-free, subluminal" |

- The record's exact-AQUAL quadrupole for this kernel: 7.70x (canonical) and 8.83x (alt) the Park 2026 two-sigma ceiling at g_ext = 2.32e-10 (`hunt_2026/f24_aqual_quadrupole_rar_kernel.out` lines 8 and 11); the prereg's gate G01 figure 4-5x was computed for the exact exponential mu = 1 - exp(-x) (`qwen_claude_field_theory/closure_2026/g00_contract.md` line 7), not for this nu.
- Carried by a dynamical clock the same kernel fails a health condition (`real_research/reviews/THE_THEORY_AS_IT_STANDS_2026-09-22.md` line 275).

### A2 — The bare law of form B, unscreened: AQUAL with mu = x/(1+x) (v3 / v3s at Lstar -> 0; form A; readings E2, CW1, DR4BR1 BL)

The record names this reading Arm A's (`prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md` lines 11-12); its kernel is not Arm A's (`covariant_push_2026_10_22/V3_FULL_PICTURE.md` line 81: no transfer of passes between kernels).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `prep_2026/gaia_dr4_prep/NOTE_2026-10-22_FORK_SCORING_PRE_DR4.md:71` | "1.167" |
| A0 | INPUT ONLY | `rebuild_2026_10_22/AX1_action_for_law/README.md:33` | "by hand in every class." |
| NP | NO PARTICLE | `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md:8` | "No dark-matter particle." |
| SS | FAILS | `README.md:183` | "the unscreened law fails" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | PASSES | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:25` | "\| Rotation curves (SPARC) \| pass \|" |
| LG | NOT DECIDED | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:32` | "LAW LEVEL HOLDS by the frozen gate (the blind regrade reads NOT SEPARATED on canonical)" |
| GW | NOT EVALUATED | looked: no record line computes c_T for v3 at Lstar -> 0; FINAL_THEORY line 38 is for the screened action | "" |
| CL | FAILS | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:29` | "fail, +0.4675 / +0.4345 dex" |
| CM | FAILS | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:27` | "fail: needs a cold component of 5.41 times the baryons" |
| HL | NOT EVALUATED | looked: THEORY_V3_DRAFT.md H4/I1 grade v3 with the stiffness; no health lane at Lstar -> 0 | "" |

- Its own wide-binary numbers: E2 AQUAL 1.167 / 1.199 at the primary field, inside Arm A's band on each footing (NOTE line 71); 1.145 / 1.173 at the alternative field (line 72); CW1 plain QUMOND 1.149 / 1.208; DR4BR1 BL with this kernel 1.1925 / 1.2325, above the band top (`closure_2026_11_25/DR4BR1_outcome_branch_registry/README.md` lines 25-26). WB reads DOES NOT REDUCE because the kernel differs; it is the nearest relative.
- The record's statement of the whole class: `rebuild_2026_10_22/AX1_action_for_law/README.md` line 1, NO UNSCREENED ACTION GIVES THE LAW AND PASSES THE SOLAR SYSTEM.

### A3 — v3 -> v3s -> v3s with the Pi^6 blend (the law's adopted action; screened by Lstar >= 21.7 / 22.9 pc)

Action: `closure_2026_11_07/FINAL_THEORY_2026_11_07.md` line 17; equations `closure_2026_11_06/EQUATIONS_IN_ORDER.md`. Static limit at Lstar -> 0 is AQUAL with mu = x/(1+x) (row A2).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md:7` | "v3s wide binaries are screened and Newtonian" |
| A0 | INPUT ONLY | `finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md:8` | "a0 is put in by hand." |
| NP | NO PARTICLE | `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md:8` | "No dark-matter particle." |
| SS | PASSES | `closure_2026_11_07/FINAL_THEORY_2026_11_07.md:36` | "\| Cassini, planets \| PASS, margin >= 4.8e7 \|" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row; the 10-24 K_z FAIL (V3S_FINAL_VERDICT line 49) predates DR4 | "" |
| RC | PASSES | `closure_2026_11_07/FINAL_THEORY_2026_11_07.md:40` | "PASS both footings, rms 0.054-0.056 dex" |
| LG | PASSES | `closure_2026_11_07/FINAL_THEORY_2026_11_07.md:41` | "Galaxy lensing = dynamics (KiDS, gas measured by kinetic SZ) \| PASS" |
| GW | PASSES | `rebuild_2026_10_22/AX1_action_for_law/AUDIT.md:41` | "c_T = c (C8)" |
| CL | FAILS | `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md:45` | "FAIL (data robust; no μ_K fixes it, S4)" |
| CM | FAILS | `covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md:46` | "FAIL (512³ production pending, §5)" |
| HL | NOT DECIDED | `finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md:24` | "Constraints act instantaneously" |

- The screen's purpose in the record's words is quoted in MISSING.md.

### A4 — Form B (rules 1-6; PAPER72; the bounded closure statement BCS1)

Form: `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md`; rule 6 `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `closure_2026_11_25/DR4BR1_outcome_branch_registry/README.md:15` | "form B (screened): Newtonian" |
| A0 | INPUT ONLY | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:18` | "a0 = kappa c sqrt(G rho_DE) with kappa = 1/2 FITTED" |
| NP | NO PARTICLE | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:10` | "never a particle" |
| SS | PASSES | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:26` | "pass, carried (B equals the law inside the truncation radius)" |
| MW | NOT DECIDED | `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md:24` | "vector LEVEL (chi2 form B 7.72, best predicted halo 7.24, Delta -0.48)" |
| RC | PASSES | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:25` | "pass, rms 0.0563 / 0.0558 against a line of 0.0660" |
| LG | FAILS | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:32` | "fail on B21's pooled points, worst -0.635 dex" |
| GW | NOT EVALUATED | looked: no c_T row for form B as such (SCORECARD, PAPER72); v3s's line holds inside the truncation radius | "" |
| CL | FAILS | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:34` | "fail: ZN4 +4.41 with statistics only" |
| CM | PASSES | `closure_2026_11_09/OWNER_DECISION_2026-11-09_FINAL_FORM_B.md:27` | "pass: that component is in B" |
| HL | NOT DECIDED | `STANDING.md:102` | "Form B is not a complete relativistic theory." |

- The adopted form of the record. Its wide-binary prediction is Newtonian (CQ2), the opposite end from Arm A.

### A5 — Form B family, joint members (NOGO1 setting; JCL1 doors TDK1, MSE1, KRR1, FLH1, AEK1, OUT1, TCM1, CKC1; SLP1; NEON01-07)

Setting: `closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md` line 18. Verdict: `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md` line 14 (NOT CONSTRUCTIBLE in form B's action family).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | NOT EVALUATED | looked: no wide-binary line in the RESULT / THEOREM files of TDK1, MSE1, KRR1, FLH1, AEK1, OUT1, TCM1, CKC1, SLP1, NEON01-07 | "" |
| A0 | INPUT ONLY | `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:9` | "kappa = 1/2 FITTED" |
| NP | NO PARTICLE | `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:8` | "Cold dark energy is a gravitating field component, never a particle." |
| SS | NOT DECIDED | `closure_2026_11_28/TCM1_tensor_cone_matched/RESULT.md:128` | "NOT EVALUABLE" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT EVALUATED | looked: the joint lanes grade cosmology and the halo joint, not rotation curves | "" |
| LG | FAILS | `closure_2026_11_24/KRR1_kids_large_radius_reread/RESULT.md:13` | "STILL FAILS" |
| GW | NOT DECIDED | `closure_2026_11_24/TDK1_tidal_keyed_stiffness/RESULT.md:19` | "FAILS LINEAR, SELF-SCREENED (AMPLITUDE-DEPENDENT)" |
| CL | NOT EVALUATED | looked: JOINT_CLOSURE_STATEMENT.md section 6 lists clusters under AEK1 as not computed | "" |
| CM | FAILS | `closure_2026_11_24/TDK1_tidal_keyed_stiffness/RESULT.md:21` | "FAILS COSMOLOGY" |
| HL | FAILS | `neon_push/work/NEON06_conformal_repulsion_triage/RESULT.md:20` | "HEALTH FAILS" |

- Members differ: TDK1 and NEON05 pass the static Solar System; NEON05 passes c_T; SLP1 passes its ghost gate before its key closed. The row word is the strongest common reading; see the member files.

### A6 — THE COMPLETION v4-v10 (AeST embedding carrying the Route A kernel)

`opus_48_extended_research/papers/THE_COMPLETION.md` (v9 DOI 10.5281/zenodo.21895046; v10 errata 2026-11-25). Its section 1.1 names the kernel nu_RAR exactly (`hunt_2026/SUPPORT_BRIEF_FOR_ASTRA_2026-09-04.md` line 45).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | REDUCES | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:921` | "AQUAL — the framework's own quasi-static limit" |
| A0 | INPUT ONLY | `opus_48_extended_research/papers/THE_COMPLETION.md:21` | "TARGET relation, not a derivation." |
| NP | NO PARTICLE | `opus_48_extended_research/papers/THE_COMPLETION.md:304` | "What does not exist is a dark-matter *particle*" |
| SS | FAILS | `opus_48_extended_research/papers/THE_COMPLETION.md:16` | "Solar-System EFE quadrupole 6.2×/6.8× (QUMOND) over the Cassini/Park ceiling" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | PASSES | `opus_48_extended_research/papers/THE_COMPLETION.md:26` | "its fit to SPARC" |
| LG | PASSES | `opus_48_extended_research/papers/THE_COMPLETION.md:256` | "M_dyn/M_lens = 1 exactly" |
| GW | PASSES | `opus_48_extended_research/papers/THE_COMPLETION.md:272` | "c_T = 1 exact" |
| CL | NOT DECIDED | `qwen_claude_field_theory/closure_2026/DEPENDENCY_MAP_2026-08-22.md:366` | "galaxy clusters (48% at R500" |
| CM | FAILS | `opus_48_extended_research/papers/THE_COMPLETION.md:10` | "The single-field dark sector is EXCLUDED" |
| HL | NOT DECIDED | `opus_48_extended_research/papers/THE_COMPLETION.md:275` | "negative in-window at trace charge" |

- The one relativistic completion in the record whose quasi-static limit is Arm A's kernel. Its own v10 says it is no longer a viable field theory (`STANDING.md` lines 110-113). Also: the preferred-frame parameter alpha1 = -2(K_B+2), untunable (`qwen_claude_field_theory/closure_2026/V9_PPN_KILL_VERDICT.md` line 27).

### A7 — The generalised completion (v9 plus the aether couplings c2, c4)

`qwen_claude_field_theory/closure_2026/THE_GENERALIZED_COMPLETION.md` line 12.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | NOT EVALUATED | looked: THE_GENERALIZED_COMPLETION.md line 20 uses a different kernel G(y); no wide-binary number | "" |
| A0 | INPUT ONLY | `qwen_claude_field_theory/closure_2026/THE_GENERALIZED_COMPLETION.md:45` | "INPUT, honestly" |
| NP | NO PARTICLE | `qwen_claude_field_theory/closure_2026/THE_GENERALIZED_COMPLETION.md:54` | "condensate" |
| SS | FAILS | `qwen_claude_field_theory/closure_2026/GEN_AEST_PPN_VERDICT.md:8` | "fails preferred-frame PPN on the ENTIRE ghost-free locus" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | PASSES | `qwen_claude_field_theory/closure_2026/THE_GENERALIZED_COMPLETION.md:33` | "PASS — SOLID" |
| LG | PASSES | `qwen_claude_field_theory/closure_2026/THE_GENERALIZED_COMPLETION.md:35` | "Φ and Ψ derived independently" |
| GW | PASSES | `qwen_claude_field_theory/closure_2026/THE_GENERALIZED_COMPLETION.md:27` | "c_T = 1 EXACTLY regardless of c₂, c₄" |
| CL | NOT EVALUATED | looked: no cluster line in THE_GENERALIZED_COMPLETION.md | "" |
| CM | FAILS | `STANDING.md:410` | "single-field dark sector" |
| HL | NOT DECIDED | `qwen_claude_field_theory/closure_2026/THE_GENERALIZED_COMPLETION.md:39` | "aether spin-0 at repair locus OWED" |

### A8 — FC-AeST family (exact-exponential kernel; FC-FINAL with the sharp mu_10)

`qwen_claude_field_theory/closure_2026/FC_AEST/THEORY.md` line 19; `qwen_claude_field_theory/fc8_closure_2026/FROZEN_CANDIDATE.md` lines 33-34.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `qwen_claude_field_theory/closure_2026/FC_AEST/STATUS.md:193` | "undershooting the registered DR4 band 1.16–1.23" |
| A0 | INPUT ONLY | `qwen_claude_field_theory/fc8_closure_2026/FROZEN_CANDIDATE.md:11` | "a₀ is a fundamental constant" |
| NP | NO PARTICLE | `qwen_claude_field_theory/fc8_closure_2026/FROZEN_CANDIDATE.md:37` | "AeST Q-sector" |
| SS | FAILS | `qwen_claude_field_theory/closure_2026/FC_AEST/STATUS.md:110` | "exact-exponential kernel is eliminated by Cassini" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT DECIDED | `qwen_claude_field_theory/closure_2026/FC_AEST/STATUS.md:143` | "RAR 0.108→0.123/0.127 dex" |
| LG | PASSES | `qwen_claude_field_theory/fc8_closure_2026/RESULTS.md:17` | "weak-field Φ=Ψ PASS" |
| GW | PASSES | `qwen_claude_field_theory/fc8_closure_2026/RESULTS.md:13` | "PASS (derived, c_T=c, Q_T>0, N_T=2)" |
| CL | NOT EVALUATED | looked: no cluster line in FC_AEST/STATUS.md or fc8 RESULTS.md | "" |
| CM | NOT DECIDED | `qwen_claude_field_theory/fc8_closure_2026/RESULTS.md:19` | "growth NOT-EXCLUDED" |
| HL | FAILS | `qwen_claude_field_theory/fc8_closure_2026/FC_FINAL_finite_k_and_alpha2_SUMMARY.md:39` | "FAILED-inherited (J_10 does not cure)" |

- The sharp kernel passes Cassini Q2 (STATUS.md line 100) and in the same stroke predicts Newtonian wide binaries (line 193): the record's first statement of the Cassini-wide-binary lock.

### A9 — York / CMC MOND (khronometric with a global York time)

`qwen_claude_field_theory/theory_2026/york/CANDIDATE_ACTION.md` lines 35 and 45.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `qwen_claude_field_theory/theory_2026/york/ESCREEN_Q2_VERDICT.md:57` | "Cassini-passing screen forces the registered gamma_v=1.2139 down to ~1.03–1.07" |
| A0 | BUILT IN | `qwen_claude_field_theory/theory_2026/york/YORK_CAUSAL_GATE_VERDICT.md:6` | "a0 = c\|K\|/Z" |
| NP | NO PARTICLE | `qwen_claude_field_theory/theory_2026/york/YORK_CAUSAL_GATE_VERDICT.md:30` | "particle-dark-matter-free is achievable" |
| SS | FAILS | `qwen_claude_field_theory/theory_2026/york/FINAL_VERDICT.md:18` | "G_eff = 2G, solar-system gravity doubled." |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT EVALUATED | looked: no SPARC line in theory_2026/york/FINAL_VERDICT.md | "" |
| LG | FAILS | `qwen_claude_field_theory/theory_2026/york/GATE2_D_VERDICT.md:37` | "Lensing — FAIL" |
| GW | PASSES | `qwen_claude_field_theory/theory_2026/york/FINAL_VERDICT.md:20` | "c_T²=1 exactly" |
| CL | NOT EVALUATED | looked: no cluster line in the York verdict files | "" |
| CM | NOT EVALUATED | looked: FINAL_VERDICT.md line 17 gives the background only | "" |
| HL | FAILS | `qwen_claude_field_theory/theory_2026/york/YORK_CAUSAL_GATE_VERDICT.md:12` | "TEST 2 (causality): FAIL" |

### A10 — MMG / 2-DOF constraint MOND (PAPER2)

`qwen_claude_field_theory/FINAL_THEORY_MMG_CONSOLIDATED_2026-08-27.md` line 20; label withdrawn (line 4).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `qwen_claude_field_theory/closure_2026/REFEREE_REPORT_FINAL.md:15` | "mu_n predicts gamma_v=1.0040/1.0001" |
| A0 | INPUT ONLY | `qwen_claude_field_theory/FINAL_THEORY_MMG_CONSOLIDATED_2026-08-27.md:30` | "remain FITTED, never derived" |
| NP | NOT EVALUATED | looked: REFEREE_REPORT_FINAL.md line 15: a dust-like integration constant, not graded as a particle | "" |
| SS | FAILS | `qwen_claude_field_theory/papers_2026/PAPER2_mmg_conditional_closure.md:16` | "γ_PPN = 0 exactly" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT DECIDED | `qwen_claude_field_theory/FINAL_THEORY_MMG_CONSOLIDATED_2026-08-27.md:53` | "SPARC RAR rms degrades 0.108 → 0.123/0.127 dex" |
| LG | FAILS | `qwen_claude_field_theory/closure_2026/REFEREE_REPORT_FINAL.md:12` | "M24 KiDS lensing RAR Delta-chi2 = +403 to +498" |
| GW | NOT DECIDED | `qwen_claude_field_theory/FINAL_THEORY_MMG_CONSOLIDATED_2026-08-27.md:39` | "c_T = c, Q_T > 0" |
| CL | FAILS | `qwen_claude_field_theory/closure_2026/REFEREE_REPORT_FINAL.md:12` | "cluster lensing shortfall doubles" |
| CM | NOT EVALUATED | looked: PAPER2 lines 29-30: the FLRW linear scalar sector is empty | "" |
| HL | FAILS | `qwen_claude_field_theory/papers_2026/PAPER2_mmg_conditional_closure.md:24` | "Matter non-conservation at Newtonian order" |

### A11 — Nonlocal: Deffayet-Woodard kernels and CCNL-MOND

`qwen_claude_field_theory/closure_2026/audit_deffayet_woodard_nonlocal_2026.md` line 7; `.../candidate_ccnl_2026/CCNL_MOND_CANDIDATE.md` line 34 (dead at gate 7, line 12).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | NOT EVALUATED | looked: audit_deffayet_woodard_nonlocal_2026.md and CCNL_MOND_CANDIDATE.md give no wide-binary number | "" |
| A0 | INPUT ONLY | `qwen_claude_field_theory/closure_2026/audit_deffayet_woodard_nonlocal_2026.md:32` | "a0 is a free scale; nothing forbids it" |
| NP | NO PARTICLE | `qwen_claude_field_theory/closure_2026/candidate_ccnl_2026/CCNL_MOND_CANDIDATE.md:38` | "the dark energy, and the dust" |
| SS | NOT DECIDED | `qwen_claude_field_theory/closure_2026/audit_deffayet_woodard_nonlocal_2026.md:18` | "NOT ADDRESSED" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | PASSES | `qwen_claude_field_theory/closure_2026/audit_deffayet_woodard_nonlocal_2026.md:15` | "PASS but IMPOSED" |
| LG | NOT DECIDED | `qwen_claude_field_theory/closure_2026/candidate_ccnl_2026/CCNL_MOND_CANDIDATE.md:7` | "the KiDS-1000 isolated rail at Δχ² ≥ +100" |
| GW | FAILS | `qwen_claude_field_theory/closure_2026/candidate_ccnl_2026/NONLOCAL_KERNEL_LINEAR_INSTABILITY_VERDICT.md:99` | "excess $2\times10^9$" |
| CL | NOT EVALUATED | looked: no cluster verdict line for the Deffayet-Woodard audit | "" |
| CM | NOT DECIDED | `qwen_claude_field_theory/closure_2026/audit_deffayet_woodard_nonlocal_2026.md:27` | "ASSERTED" |
| HL | FAILS | `STANDING.md:409` | "are unstable at linear in-in order" |

### A12 — Bimetric / BIMOND as written in the record (CFG232 door 13; WF2 derivative bimetric)

`qwen_claude_field_theory/closure_2026/bimetric_secondfield/WF2_DERIVATIVE_BIMETRIC_GATE_REPORT_2026-09-09.md` lines 9-10.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | NOT EVALUATED | looked: no wide-binary number in CFG232_door13_bimond or WF2 | "" |
| A0 | INPUT ONLY | `campaign_fresh_gravity/CFG232_door13_bimond/README.md:47` | "not derived" |
| NP | NOT EVALUATED | looked: CFG232 and WF2 do not grade a particle | "" |
| SS | FAILS | `campaign_fresh_gravity/CFG232_door13_bimond/README.md:49` | "the bound" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | FAILS | `qwen_claude_field_theory/closure_2026/bimetric_door/BIMETRIC_PRICE.md:20` | "HR-ghost-free ⇒ anti-MOND, no flat curves / BTFR." |
| LG | FAILS | `qwen_claude_field_theory/closure_2026/bimetric_secondfield/WF2_DERIVATIVE_BIMETRIC_GATE_REPORT_2026-09-09.md:141` | "MOND/slip incompatibility" |
| GW | NOT DECIDED | `campaign_fresh_gravity/CFG232_door13_bimond/README.md:51` | "UNDEFINED for the relative TT modes" |
| CL | NOT EVALUATED | looked: no cluster line in CFG232 or WF2 | "" |
| CM | NOT DECIDED | `campaign_fresh_gravity/CFG232_door13_bimond/README.md:43` | "UNDEFINED" |
| HL | FAILS | `qwen_claude_field_theory/closure_2026/bimetric_secondfield/WF2_DERIVATIVE_BIMETRIC_GATE_REPORT_2026-09-09.md:151` | "DEAD for the requested healthy MOND theory" |

### A13 — Modified inertia (MI) branch (the published MI action and its gated wide-binary branch)

`STANDING.md` line 1164; closed as physics by lensing (`STANDING.md` line 398; prereg line 839).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:85` | "1.0004–1.0006" |
| A0 | INPUT ONLY | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:893` | "FITTED, NOT DERIVED" |
| NP | NO PARTICLE | `STANDING.md:1154` | "no new particle" |
| SS | NOT DECIDED | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:717` | "suppresses the anomaly" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | PASSES | `STANDING.md:1195` | "fit within 0.0084 dex" |
| LG | FAILS | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:835` | "21.2σ" |
| GW | NOT EVALUATED | looked: no tensor-speed line for the MI action in the prereg or STANDING section 2 | "" |
| CL | FAILS | `STANDING.md:1400` | "the cluster constraint transfer to a modified-inertia reading? It does" |
| CM | FAILS | `STANDING.md:1295` | "reduced by a factor ~59, not closed" |
| HL | FAILS | `STANDING.md:1164` | "Ostrogradsky-unstable" |

### A14 — THE_ACTION 2026-09-05 (Arm B: khronometric clock, MOND scalar, coherence length xi)

`qwen_claude_field_theory/closure_2026/THE_ACTION_2026-09-05.md` line 8; structure declared CARRIER (prereg line 1256).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1229` | "1.0000 ± 0.0025" |
| A0 | INPUT ONLY | `qwen_claude_field_theory/closure_2026/THE_ACTION_2026-09-05.md:21` | "provably underivable by this action" |
| NP | PARTICLE | `qwen_claude_field_theory/closure_2026/THE_ACTION_2026-09-05.md:123` | "one species at the neutrino temperature" |
| SS | PASSES | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1212` | "ξ ≥ 4.00 pc" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT DECIDED | `qwen_claude_field_theory/closure_2026/THE_ACTION_2026-09-05.md:61` | "SPARC neither sees nor excludes the bump" |
| LG | PASSES | `fable_independent_2026/L24_LENSING.md:47` | "M_lens(<r) = M_dyn(<r) identically" |
| GW | PASSES | `qwen_claude_field_theory/closure_2026/THE_ACTION_2026-09-05.md:55` | "tensor ω² = k² exactly" |
| CL | NOT DECIDED | `STANDING.md:378` | "stands unexplained" |
| CM | FAILS | `STANDING.md:378` | "the dark-sector no-go is complete on the action's own terms" |
| HL | FAILS | `fable_independent_2026/L33_SCALAR_CONE.md:101` | "D2 FAIL" |

- Its NP word is PARTICLE because its section 7 adds a thermal relic; that completion is itself closed (`STANDING.md` line 378). Without section 7 the action has no particle.

### A15 — C-H and C-H/K (the G03 covariant action; L340)

`qwen_claude_field_theory/closure_2026/g03_covariant_action_2026/ACTION.md` line 97; `real_research/reviews/THE_THEORY_AS_IT_STANDS_2026-09-22.md` line 267.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | NOT EVALUATED | looked: SYN line 48 says wide binaries keep their EFE; no gamma_v number | "" |
| A0 | INPUT ONLY | `qwen_claude_field_theory/closure_2026/g03_covariant_action_2026/ACTION.md:22` | "is not imposed by the action" |
| NP | NOT EVALUATED | looked: the C-H family's dark sector is graded in other lanes (khronon dust, BSK3) | "" |
| SS | PASSES | `STANDING.md:323` | "KM3 finds the Solar-System 1PN metric is GR's." |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | PASSES | `real_research/reviews/THE_THEORY_AS_IT_STANDS_2026-09-22.md:278` | "Δχ² = −0.8 / +0.5 against ν_RAR" |
| LG | FAILS | `STANDING.md:335` | "it passed every gate until cosmic shear, which it FAILS" |
| GW | NOT DECIDED | `STANDING.md:321` | "early per switching shell" |
| CL | NOT DECIDED | `STANDING.md:353` | "NOT PASSED" |
| CM | NOT DECIDED | `STANDING.md:331` | "passes growth, KiDS and the forest together" |
| HL | NOT DECIDED | `real_research/reviews/THE_THEORY_AS_IT_STANDS_2026-09-22.md:293` | "every scalar completion fails" |

### A16 — Settling model and Arm C (hierarchical ownership; rules, not actions)

Arm C: prereg Amendment 13 (lines 1286-1300); settling model `campaign_fresh_gravity/WORKING_MODEL_SETTLED_PHANTOM_2026-10-06.md` line 11.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1300` | "(exactly Newtonian)" |
| A0 | INPUT ONLY | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1286` | "fitted" |
| NP | NO PARTICLE | `campaign_fresh_gravity/WORKING_MODEL_SETTLED_PHANTOM_2026-10-06.md:5` | "No dark-matter particle species is added." |
| SS | PASSES | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1295` | "below Cassini's quadrupole bound" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT DECIDED | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1318` | "it passes 9 of 14 gates" |
| LG | NOT EVALUATED | looked: no lensing verdict for Arm C in Amendment 13 | "" |
| GW | NOT EVALUATED | looked: a rule, not an action; no tensor sector | "" |
| CL | FAILS | `campaign_fresh_gravity/WORKING_MODEL_SETTLED_PHANTOM_2026-10-06.md:49` | "FAILS in clusters and groups" |
| CM | NOT DECIDED | `campaign_fresh_gravity/WORKING_MODEL_SETTLED_PHANTOM_2026-10-06.md:52` | "TENSION" |
| HL | NOT EVALUATED | looked: a rule, not an action | "" |

### A17 — Derivation chain (Amendment 14; DR4BR1 branch BS)

Prereg lines 1413-1414; action `real_research/derivation_chain_2026/README.md` line 31.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md:1435` | "1.0725 (canonical) / 1.0900 (alt)" |
| A0 | BUILT IN | `real_research/derivation_chain_2026/README.md:20` | "TIED inside the action" |
| NP | NOT EVALUATED | looked: the chain's fluid is a field (ACTIONS_AND_NOGOS.md row FK1); no particle line | "" |
| SS | PASSES | `real_research/derivation_chain_2026/README.md:79` | "PPN gamma = 1 and alpha_3 = 0 (FP2)" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT EVALUATED | looked: no SPARC line in the derivation-chain README | "" |
| LG | FAILS | `real_research/derivation_chain_2026/README.md:92` | "KiDS with the web's external field FAILS for H_K1" |
| GW | PASSES | `real_research/derivation_chain_2026/README.md:79` | "c_T = 1" |
| CL | NOT EVALUATED | looked: no cluster verdict line in the derivation-chain README | "" |
| CM | NOT DECIDED | `real_research/derivation_chain_2026/README.md:90` | "UNDECIDED until the nonlinear phantom is computed" |
| HL | NOT DECIDED | `real_research/derivation_chain_2026/README.md:63` | "diverges logarithmically at the universal horizon" |

### A18 — Filtered QUMOND rules (KT16/17; CZ local and tidal rules; field equations with no action)

`rebuild_2026_10_22/KT17_mond_radius_filter/README.md` line 5; `claude_goal_2026_11_03/CZ5_local_rule_3d_regrade/README.md` line 1 (no filter form survives).

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/README.md:1` | "read the local rule as Newton" |
| A0 | INPUT ONLY | `claude_goal_2026_11_03/CZ2_filter_regrade_newtonian_efe/README.md:3` | "held fixed" |
| NP | NO PARTICLE | `claude_goal_2026_11_03/CZ2_filter_regrade_newtonian_efe/README.md:3` | "No cold component, no particle." |
| SS | FAILS | `claude_goal_2026_11_03/CZ5_local_rule_3d_regrade/README.md:1` | "fails Cassini (13.3x canonical, 18.1x alt)" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT EVALUATED | looked: KT17 README line 1 lists SPARC as owed | "" |
| LG | NOT EVALUATED | looked: KT17 README line 1 lists lensing as owed | "" |
| GW | NOT EVALUATED | looked: no action, no tensor sector (AX1 AUDIT section 4) | "" |
| CL | NOT EVALUATED | looked: KT17 README line 1 lists clusters as owed | "" |
| CM | NOT EVALUATED | looked: no action | "" |
| HL | NOT EVALUATED | looked: no action | "" |

### A19 — Route E (cold sector; retired 2026-11-01)

`rebuild_2026_10_22/OWNER_DECISION_2026-11-01_RETIRE_COLD_SECTOR.md`; final grade `rebuild_2026_10_22/FG1_final_grade/README.md` line 1.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | DOES NOT REDUCE | `rebuild_2026_10_22/GD1_route_e_mw_dr4/README.md:75` | "Newtonian by construction" |
| A0 | EXCLUDED | `rebuild_2026_10_22/EM1_emergent_dust_law/README.md:1` | "into a coincidence" |
| NP | NO PARTICLE | `rebuild_2026_10_22/CLOSURE_TABLE_2026-11-01_DRAFT.md:3` | "never a particle" |
| SS | NOT EVALUATED | looked: EW1 matrix row R12: UNGRADED | "" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row; GD1's earlier FAIL is not a DR4 scorer row | "" |
| RC | NOT DECIDED | `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv:13` | "MIXED: FG1 C1 S PASS, C2 S FAIL" |
| LG | FAILS | `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv:13` | "FAIL: KiDS isolated Ln FAIL all four candidates" |
| GW | NOT EVALUATED | looked: EW1 matrix row R12: UNGRADED | "" |
| CL | FAILS | `rebuild_2026_10_22/CLOSURE_TABLE_2026-11-01_DRAFT.md:26` | "FAIL on measured gas" |
| CM | NOT DECIDED | `rebuild_2026_10_22/CLOSURE_TABLE_2026-11-01_DRAFT.md:40` | "Window, not a pass." |
| HL | NOT EVALUATED | looked: EW1 matrix row R12: UNGRADED | "" |

### A20 — Tidal-khronon (Gen-1; Gen-2 repair)

`qwen_claude_field_theory/theory_2026/RESEARCH_STATUS_FROZEN.md` line 7.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | NOT EVALUATED | looked: no wide-binary line in FIRST_PRINCIPLES_VERDICT.md | "" |
| A0 | INPUT ONLY | `qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md:22` | "No. Input." |
| NP | NOT EVALUATED | looked: FIRST_PRINCIPLES_VERDICT.md line 22: the action supplies no dark energy of its own | "" |
| SS | NOT DECIDED | `qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md:39` | "healthy, but with the full DHF/Cassini tension of AQUAL mu_1." |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | PASSES | `qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md:15` | "v^4 = G M a0 exact" |
| LG | NOT EVALUATED | looked: no lensing line in FIRST_PRINCIPLES_VERDICT.md | "" |
| GW | FAILS | `qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md:37` | "Excluded by ~29 orders of magnitude." |
| CL | NOT EVALUATED | looked: no cluster line | "" |
| CM | NOT EVALUATED | looked: no CMB line | "" |
| HL | PASSES | `qwen_claude_field_theory/theory_2026/FIRST_PRINCIPLES_VERDICT.md:18` | "gradient-stable at every finite X" |

### A21 — Particle families (Path A dark medium, quarantined; QX28; HF1/HC1; nuHDM): listed, not candidates

`particle_path_a/README.md` line 1; `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv` rows R16, R18, R22.

| col | word | source | the cited line says (verbatim) |
|---|---|---|---|
| WB | NOT EVALUATED | looked: no wide-binary line in particle_path_a/, QX28, HC1, EW4 | "" |
| A0 | INPUT ONLY | `particle_path_a/PA1_phonon_sector_triage/RESULT.md:20` | "holds only if a constant is set to make it hold" |
| NP | PARTICLE | `particle_path_a/README.md:1` | "the no-particle rule is lifted here only" |
| SS | NOT DECIDED | `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv:17` | "FAIL: inherited AQUAL Q2" |
| MW | NOT EVALUATED | looked: the DR4 Milky Way scorers (MWB1, LFL1) scored form B only (RESULT_MILKY_WAY_2026-12-02.md); not this row | "" |
| RC | NOT DECIDED | `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv:19` | "PASS: Z +0.012 / -0.018" |
| LG | NOT DECIDED | `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv:17` | "PASS: KiDS calibration" |
| GW | NOT DECIDED | `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv:19` | "PASS: as v3s" |
| CL | FAILS | `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv:19` | "FAIL: +0.392 / +0.360 [HC1]" |
| CM | FAILS | `particle_path_a/PA2_local_phase_rule/RESULT.md:19` | "FAILS" |
| HL | NOT DECIDED | `particle_path_a/PA1_phonon_sector_triage/RESULT.md:17` | "clears only if u and k are chosen" |

- Members differ (HC1 passes Cassini, QX28 inherits the AQUAL quadrupole failure). Excluded from the missing statement by the no-particle rule.

## Table B — published relativistic completions of AQUAL-type gravity (literature, PROVISIONAL)

| id | candidate | WB | A0 | NP | SS | MW | RC | LG | GW | CL | CM | HL |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B1 | AQUAL / RAQUAL (Bekenstein & Milgrom 1984) | REDUCES ONLY BY CHOICE | INPUT ONLY | PARTICLE | NOT DECIDED | NOT EVALUATED | PASSES | PASSES | NOT EVALUATED | FAILS | NOT EVALUATED | NOT DECIDED |
| B2 | TeVeS (Bekenstein 2004; Sanders' stratified and biscalar forms as precursors) | DOES NOT REDUCE | INPUT ONLY | PARTICLE | NOT DECIDED | NOT EVALUATED | PASSES | PASSES | FAILS | FAILS | NOT DECIDED | FAILS |
| B3 | BIMOND (Milgrom 2009) | REDUCES ONLY BY CHOICE | INPUT ONLY | NOT EVALUATED | NOT DECIDED | NOT EVALUATED | PASSES | PASSES | NOT DECIDED | NOT EVALUATED | NOT EVALUATED | NOT DECIDED |
| B4 | Nonlocal metric MOND (Deffayet, Esposito-Farese & Woodard 2011/2014; Deffayet & Woodard 2025) | NOT EVALUATED | INPUT ONLY | NO PARTICLE | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | PASSES | NOT DECIDED | NOT EVALUATED | NOT DECIDED | NOT DECIDED |
| B5 | AeST (Skordis & Zlosnik 2021) | REDUCES ONLY BY CHOICE | INPUT ONLY | NO PARTICLE | NOT EVALUATED | NOT EVALUATED | PASSES | NOT DECIDED | PASSES | NOT DECIDED | PASSES | NOT DECIDED |
| B6 | Khronon MOND (Blanchet & Marsat 2011; dynamics by Flanagan 2023) | DOES NOT REDUCE | INPUT ONLY | NOT EVALUATED | PASSES | NOT EVALUATED | NOT DECIDED | NOT EVALUATED | PASSES | NOT EVALUATED | NOT EVALUATED | NOT DECIDED |
| B7 | Horava-MOND (Sanders 2011; Bonetti & Barausse 2015) | REDUCES ONLY BY CHOICE | INPUT ONLY | NOT EVALUATED | PASSES | NOT EVALUATED | PASSES | NOT EVALUATED | NOT DECIDED | NOT EVALUATED | NOT EVALUATED | NOT DECIDED |
| B8 | Relativistic khronon theory (Blanchet & Skordis 2024; Khronon-Tensor 2025) | NOT EVALUATED | INPUT ONLY | NO PARTICLE | PASSES | NOT EVALUATED | PASSES | NOT EVALUATED | PASSES | NOT EVALUATED | NOT DECIDED | NOT DECIDED |
| B9 | Generalised Einstein-aether MOND (Zlosnik, Ferreira & Starkman 2007) | REDUCES ONLY BY CHOICE | INPUT ONLY | NOT EVALUATED | PASSES | NOT EVALUATED | PASSES | NOT EVALUATED | PASSES | NOT EVALUATED | FAILS | NOT DECIDED |
| B10 | Arm A's kernel in the quasi-static limit, theory-independent (inherited by every AQUAL or QUMOND limit with this nu) | REDUCES | INPUT ONLY | NOT EVALUATED | FAILS | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED | NOT EVALUATED |

### B1 — AQUAL / RAQUAL (Bekenstein & Milgrom 1984)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | REDUCES ONLY BY CHOICE | Famaey & McGaugh 2012, Living Rev. Rel.; sec. 6.2-6.3; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "near the Sun the Galactic field is about 1.5 a0, which raises effective G by up to about 50% in wide binaries" |
| A0 | INPUT ONLY | Milgrom 2022; Intro Eq. 1; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "is called a numerical coincidence, not derived" |
| NP | PARTICLE | Famaey & McGaugh 2012; sec. 6.6.4; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "residual cluster mass is about ×2; if neutrinos, m ≈ 2 eV" |
| SS | NOT DECIDED | Hees et al. 2016; Desmond, Hees & Famaey 2024; Table 2; Table 1; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "For the kernel nu: FAILS Q2" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| RC | PASSES | Famaey et al. 2007, PRD 75, 063002; sec. II; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the simple mu fits rotation curves as well as the standard mu (χ² ratio 0.98 ± 0.24)" |
| LG | PASSES | Bekenstein 2004 (RAQUAL); sec. II.C.1; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "relativistic AQUAL misdescribes light deflection where GR needs dark matter and is empirically falsified" |
| GW | NOT EVALUATED | none found; no RAQUAL-specific GW170817 calculation found; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| CL | FAILS | Famaey & McGaugh 2012; Angus et al. 2007; sec. 6.6.4; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "clusters keep a residual missing mass of about ×2" |
| CM | NOT EVALUATED | none found; none found; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| HL | NOT DECIDED | Bekenstein 2004 vs Famaey & McGaugh 2012; sec. I vs sec. 7.1; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "RAQUAL is acausal, with superluminal scalar waves in the MOND regime" |

- Record's grade of the same class: `closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv` row R01. Bekenstein & Milgrom 1984 itself could not be fetched; its statements come through later papers.

### B2 — TeVeS (Bekenstein 2004; Sanders' stratified and biscalar forms as precursors)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | DOES NOT REDUCE | Bekenstein 2004; sec. IV.A Eqs. 53, 57; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "The EFE of the two-field sum was not computed in anything read" |
| A0 | INPUT ONLY | Bekenstein 2004; Eq. 62; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "is put in by hand, with no dynamical link to H0 or Λ" |
| NP | PARTICLE | Skordis et al. 2006, PRL 96, 011301; text after Figs. 2, 4; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "three neutrinos of about 2 eV resolve the mismatch" |
| SS | NOT DECIDED | Bekenstein 2004; Sagi 2009; Sanders 2006; Eqs. 97-98; sec. III; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "Bekenstein's own free function strongly violates the inner-Solar-System inverse-square limits" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| RC | PASSES | Famaey et al. 2007; Zhao & Famaey 2006; sec. II-III; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "other free functions reproduce MOND fits" |
| LG | PASSES | Bekenstein 2004; sec. VI.A-B; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the same potential governs dynamics and lensing" |
| GW | FAILS | Boran, Desai, Kahya & Woodard 2018, PRD 97, 041501; sec. V; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the Shapiro delay is about 400 ± 90 days against the observed 1.7 s" |
| CL | FAILS | Feix et al. 2008; Skordis 2009; abstract; sec. 5.4; grade A; look-up lookups/lit_L1_aqual_teves_bimond.md | "TeVeS cannot explain the Bullet cluster weak-lensing map without an additional dark component" |
| CM | NOT DECIDED | Skordis et al. 2006; Skordis 2009; Dodelson & Liguori 2006; Figs. 2, 4; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the CMB fits with 3×2 eV ν" |
| HL | FAILS | Seifert 2007, PRD 76, 064002; Contaldi, Wiseman & Withers 2008; sec. V.C-D; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "Newtonian (stellar) solutions are unstable for 0 < K < 2" |

- Record's grade: EW1 row R03 (FAIL on GW170817).

### B3 — BIMOND (Milgrom 2009)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | REDUCES ONLY BY CHOICE | Milgrom 2009, PRD 80, 123536; sec. III Eq. 54; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the β = 1, α = −1 version gives the QUMOND formulation" |
| A0 | INPUT ONLY | Milgrom 2009; sec. VI Eq. 87, fn 21; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "is called a plausibility, not a corollary" |
| NP | NOT EVALUATED | Milgrom 2009; Clifton & Zlosnik 2010; sec. VI; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "there is no specific BIMOND cosmology yet" |
| SS | NOT DECIDED | Milgrom 2009; Hees et al. 2016; sec. II.A, VII; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the GR limit is asserted to meet Solar System and binary-pulsar constraints" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| RC | PASSES | Famaey & McGaugh 2012 sec. 7.8 with Desmond et al. 2024; sec. 7.8; grade S; look-up lookups/lit_L1_aqual_teves_bimond.md | "PASSES (inherited from QUMOND)" |
| LG | PASSES | Milgrom 2009; abstract, sec. V; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the potential that moves massive particles also sets lensing, as in GR" |
| GW | NOT DECIDED | Chesler & Loeb 2017; Milgrom 2013; Eq. 22; sec. V-VI; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "so the theory is not acceptable in its present form" |
| CL | NOT EVALUATED | none found; Milgrom 2009 sec. VI: not computed; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| CM | NOT EVALUATED | none found; Milgrom 2009 sec. VI; Milgrom 2022 sec. V: not computed; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| HL | NOT DECIDED | Milgrom 2009; Milgrom 2022; sec. II.A; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the Cauchy problem needs checking" |

- Record's grade: EW1 row R02; the record's own bimetric forms are row A12.

### B4 — Nonlocal metric MOND (Deffayet, Esposito-Farese & Woodard 2011/2014; Deffayet & Woodard 2025)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | NOT EVALUATED | Deffayet, Esposito-Farese & Woodard 2011; Deffayet & Woodard 2025; sec. V Eq. 12; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the weak-field limit is derived only for static, spherical, isolated sources" |
| A0 | INPUT ONLY | DEW 2011; DEW 2014; Eq. 1; sec. IV Eq. 59; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "is an input" |
| NP | NO PARTICLE | Deffayet & Woodard 2025; 2024; sec. 2.2; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "the model recovers dark matter's cosmological successes without a particle, by nonlocality" |
| SS | NOT EVALUATED | DEW 2011; sec. V; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "no PPN or pulsar calculation" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| RC | NOT EVALUATED | DEW 2011; DEW 2014; Eq. 12; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "only the BTFR asymptote is built in" |
| LG | PASSES | DEW 2011; Deffayet & Woodard 2025; sec. II, V; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "k = 1 reproduces GR-plus-halo weak lensing" |
| GW | NOT DECIDED | Boran et al. 2018 (same group, asserted); sec. V; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "no explicit c_T calculation found" |
| CL | NOT EVALUATED | none found; Deffayet & Woodard 2025 sec. 5: not computed; grade -; look-up lookups/lit_L1_aqual_teves_bimond.md | "" |
| CM | NOT DECIDED | Kim et al. 2016; Tan & Woodard 2018; Deffayet & Woodard 2024; abstracts; grade A; look-up lookups/lit_L1_aqual_teves_bimond.md | "the 2014 model's MOND enhancement is insufficient for baryon-driven structure formation" |
| HL | NOT DECIDED | DEW 2011; DEW 2014; sec. VI; grade F; look-up lookups/lit_L1_aqual_teves_bimond.md | "ghosts are avoided only by zero initial conditions on the auxiliary fields" |

- Record's grade: EW1 row R09; the record's own nonlocal kernels are row A11.

### B5 — AeST (Skordis & Zlosnik 2021)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | REDUCES ONLY BY CHOICE | Mistele 2024, PRD 110, 024062; sec. IV.1 eq. 25, sec. VII, Fig. 3; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "The quasi-static limit is one-field AQUAL for m× → ∞ and a two-field MOND for m× → 0" |
| A0 | INPUT ONLY | Skordis & Zlosnik 2021, PRL 127, 161302; Phenomenological requirements; Discussion; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "as an order of magnitude only" |
| NP | NO PARTICLE | Skordis & Zlosnik 2021; eqs. 3-4; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "comes from a shift-symmetric scalar, described as the low-energy limit of ghost condensation" |
| SS | NOT EVALUATED | Skordis & Zlosnik 2021; requirements only; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "no AeST PPN, α1/α2 or Q2 paper was found" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| RC | PASSES | Mistele 2024; sec. VI/IX; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "The value of m× makes almost no difference to radial or vertical accelerations in galaxies" |
| LG | NOT DECIDED | Mistele, McGaugh & Hossenfelder 2023, A&A 676, A100; sec. 4-5, Table 1; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "giving tension with the data, but the model is not ruled out" |
| GW | PASSES | Skordis & Zlosnik 2021; construction; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "The tensor speed equals c in all situations, and the tensor action is as in GR" |
| CL | NOT DECIDED | Durakovic & Skordis; abstract; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "Bullet cluster: no AeST calculation found" |
| CM | PASSES | Skordis & Zlosnik 2021; Figs. 1-2; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "Consistent with Planck for a range of parameters, though the MOND curves deviate by up to about 14 % for some models" |
| HL | NOT DECIDED | Skordis & Zlosnik 2022 (Minkowski stability); 2021; abstract; grade A; look-up lookups/lit_L2_aest_khronon_aether.md | "A non-propagating mode grows linearly in time and may have an unbounded Hamiltonian for momenta below about μ" |

- Record's grade: EW1 row R04 (fails Q2 through its AQUAL limit, AX1). The record's AeST embedding with Arm A's kernel is row A6.

### B6 — Khronon MOND (Blanchet & Marsat 2011; dynamics by Flanagan 2023)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | DOES NOT REDUCE | Flanagan 2023; sec. III.2, V; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "names binary star systems: the khronon perturbation is nonzero there" |
| A0 | INPUT ONLY | Blanchet & Marsat 2011, PRD 84, 044056; eqs. 4.9-4.11; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "The authors call this a numerical coincidence, and a0 stays a new constant" |
| NP | NOT EVALUATED | none found; Blanchet & Marsat 2011: not addressed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| SS | PASSES | Blanchet & Marsat 2012 summary; sec. 4.5; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "MOND effects inside Neptune's orbit are at most about 1e-12 to 1e-15" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| RC | NOT DECIDED | Bonetti & Barausse 2015 vs Flanagan 2023; sec. IV fn. 7; sec. III.2; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "the low-acceleration 1PN dynamics is strongly coupled" |
| LG | NOT EVALUATED | none found; phi = psi stated (BM12 sec. 4.4), no lensing test; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| GW | PASSES | Bonetti & Barausse 2015 eq. 13 at beta = 0, with Gumrukcuoglu, Saravani & Sotiriou 2018; eq. 13; eq. 14; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "and BM has β = 0 (BB15), so c_t = c" |
| CL | NOT EVALUATED | none found; Flanagan 2023 sec. I: not computed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| CM | NOT EVALUATED | none found; Blanchet & Marsat 2011, 2012: not computed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| HL | NOT DECIDED | Flanagan 2023; sec. IV-V; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "Instabilities arise about Minkowski" |

- Record's grade: EW1 row R07. With beta = lambda = 0, alpha2 has (beta + lambda) in its denominator (BB15 eqs. 15-16).

### B7 — Horava-MOND (Sanders 2011; Bonetti & Barausse 2015)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | REDUCES ONLY BY CHOICE | Sanders 2011, PRD 84, 084024; eq. 18; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "Sanders calls it the Bekenstein-Milgrom equation" |
| A0 | INPUT ONLY | Sanders 2011; sec. III-IV; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "is presented as the natural scale of any cosmological term (∼H0²), as an estimate only" |
| NP | NOT EVALUATED | none found; Sanders 2011 sec. IV: not addressed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| SS | PASSES | Sanders 2011; Bonetti & Barausse 2015; eqs. 21-22; BB15 eq. 73; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "gives α2 ≈ −7e-16" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| RC | PASSES | Bonetti & Barausse 2015; parameter region; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "keeps 1PN terms from spoiling rotation curves and the Tully-Fisher and Faber-Jackson relations" |
| LG | NOT EVALUATED | none found; Sanders 2011: not computed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| GW | NOT DECIDED | Sanders 2011; Bonetti & Barausse 2015 with GSS18; GSS18 bound; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "BB15 allows β ≠ 0, while GSS18 require" |
| CL | NOT EVALUATED | none found; Sanders 2011: not computed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| CM | NOT EVALUATED | none found; Sanders 2011: not computed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| HL | NOT DECIDED | Sanders 2011; Bonetti & Barausse 2015; sec. IV; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "BB15 require c_s² > 0 to avoid gradient instabilities" |

### B8 — Relativistic khronon theory (Blanchet & Skordis 2024; Khronon-Tensor 2025)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | NOT EVALUATED | Blanchet & Skordis 2024, JCAP 11 (2024) 040; sec. 3.2.5, 3.2.7 eq. 35; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "The external-field effect, wide binaries and binary stars at low acceleration do not appear in the text read" |
| A0 | INPUT ONLY | Blanchet & Skordis 2024; sec. 7; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "but a0 is not derived; it is used as 1.2e-10 m/s²" |
| NP | NO PARTICLE | Blanchet & Skordis 2024; whole paper; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "behaves as a generalised dark-matter fluid" |
| SS | PASSES | Blanchet & Skordis 2024; sec. 6.1-6.2, eqs. 123-124; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "viable in the Solar System and for binary pulsars" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| RC | PASSES | Blanchet & Skordis 2024; sec. 7; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "Recovers MOND at galactic scales in the weak-acceleration regime (stationary systems)" |
| LG | NOT EVALUATED | none found; phi = psi stated (BS25 sec. 3), no lensing test; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| GW | PASSES | Blanchet & Skordis 2024; sec. 6.2; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "β = 0 is set so that GWs travel at c; the tensor modes are luminal" |
| CL | NOT EVALUATED | none found; Blanchet & Skordis 2024: not computed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| CM | NOT DECIDED | Blanchet & Skordis 2024; abstract vs body; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "the body leaves a proper comparison with data for future work" |
| HL | NOT DECIDED | Blanchet & Skordis 2024; sec. 5, 7; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "The naive strong-coupling scale is about meV" |

- The literature parent of the record's v3 / v3s (`closure_2026_11_06/EQUATIONS_IN_ORDER.md` lines 22 and 57-58 cite BS24). Its weak-field equation is AQUAL-type with a mass term (BS24 eq. 35).

### B9 — Generalised Einstein-aether MOND (Zlosnik, Ferreira & Starkman 2007)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | REDUCES ONLY BY CHOICE | Zlosnik, Ferreira & Starkman 2007, PRD 75, 044017; sec. III eq. 12; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "which ZFS07 identify with the Bekenstein-Milgrom form" |
| A0 | INPUT ONLY | ZFS 2007; Zuntz et al. 2010; app. A; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "find the MOND branch cannot produce late-time acceleration" |
| NP | NOT EVALUATED | Zuntz et al. 2010, PRD 81, 104015; sec. IV.D; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "the field-only DM regime FAILS the CMB" |
| SS | PASSES | Bonvin et al. 2008, PRD 77, 024037; sec. III-B; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "c3 = −c1 agrees with observations" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| RC | PASSES | ZFS 2007; Halle, Zhao & Li 2008; sec. III; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "some models fit rotation curves as well as MOND" |
| LG | NOT EVALUATED | none found; ZFS 2007: not computed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| GW | PASSES | Trinh et al. 2019, PRD 99, 043515, with ZFS 2007 sec. VI; eq. 35; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "ZFS07 Sec. VI takes c1 = −c3 (so c13 = 0)" |
| CL | NOT EVALUATED | none found; not computed; grade -; look-up lookups/lit_L2_aest_khronon_aether.md | "" |
| CM | FAILS | Zuntz et al. 2010; sec. IV.D; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "no parameter set fitting WMAP" |
| HL | NOT DECIDED | ZFS 2007; sec. IV; grade F; look-up lookups/lit_L2_aest_khronon_aether.md | "First indications are healthy, but each ℱ needs its own analysis" |

- Record's grade: EW1 row R06 (FAIL on GW170817 through c13).

### B10 — Arm A's kernel in the quasi-static limit, theory-independent (inherited by every AQUAL or QUMOND limit with this nu)


| col | word | source | the look-up record says (may paraphrase the source) |
|---|---|---|---|
| WB | REDUCES | Banik et al. 2024, MNRAS 527, 4573; Table 4; grade F; look-up lookups/lit_L3_kernel_constraints.md | "eta = 1.351 in AQUAL and 1.369 in QUMOND (Banik et al. 2024, Table 4)" |
| A0 | INPUT ONLY | Q4 of the kernel look-up (TeVeS, AeST, khronon, BIMOND, DEW read); Q4; grade F; look-up lookups/lit_L3_kernel_constraints.md | "No published relativistic MOND field theory was found that derives a0 from H0, Lambda or the critical density" |
| NP | NOT EVALUATED | none found; a force law; no particle content; grade -; look-up lookups/lit_L3_kernel_constraints.md | "" |
| SS | FAILS | Hees, Famaey, Angus & Gentile 2016, MNRAS 455, 449; Desmond, Hees & Famaey 2024; Park et al. 2026; Table 2; Table 1; sec. IV.2.1; grade F; look-up lookups/lit_L3_kernel_constraints.md | "Not bold, so outside the 1-sigma Cassini range" |
| MW | NOT EVALUATED | none found; no published score against the Gaia DR4 curve of 2026-12-02; grade -; look-up lookups/lit_L3_kernel_constraints.md | "" |
| RC | NOT EVALUATED | none found; not part of the kernel-level look-up; the record's SPARC rows are in table A; grade -; look-up lookups/lit_L3_kernel_constraints.md | "" |
| LG | NOT EVALUATED | none found; a force law defines no light bending; grade -; look-up lookups/lit_L3_kernel_constraints.md | "" |
| GW | NOT EVALUATED | none found; a force law has no tensor sector; grade -; look-up lookups/lit_L3_kernel_constraints.md | "" |
| CL | NOT EVALUATED | none found; not part of the kernel-level look-up; grade -; look-up lookups/lit_L3_kernel_constraints.md | "" |
| CM | NOT EVALUATED | none found; not part of the kernel-level look-up; grade -; look-up lookups/lit_L3_kernel_constraints.md | "" |
| HL | NOT EVALUATED | none found; not part of the kernel-level look-up; grade -; look-up lookups/lit_L3_kernel_constraints.md | "" |

- Also in the look-up: Desmond, Hees & Famaey 2024 (Q2 = 29.2e-27, 8.7 sigma); Park et al. 2026 (Q2 = 3.41e-26, 15.0 sigma fiducial, 2.8-15.9 sigma over mass-to-light models). Banik et al. 2024's force boost 1.351 (AQUAL, a0 = 1.2e-10, g_e = 1.8 a0) is a non-relativistic prediction; no relativistic theory has published its own wide-binary prediction (look-up Q3).

## Also swept, not made rows

Named by the sweeps with their record verdicts; each fails or is incomplete on its own terms and none has a wide-binary limit at Arm A's kernel:
HY1 hybrid (`closure_2026_11_08/HY1_hybrid_law_plus_component/RESULT.md` line 30: rotation curves FAIL at every kappa);
CFG740 stiff hedgehog (`campaign_fresh_gravity/CFG740_sealed_wb_slope2/README.md` line 17: gamma_v - 1 about 9e-4 at 50 kAU);
AC2 / AC2q candidate successor (`closure_2026_11_07/EW1_everywhere_matrix/matrix.tsv` row R11: static = v3s);
CD26-4 / CD26-5 common action (`real_research/common_action_2026_09_26/README.md` line 3: the complete theory remains open);
FC-KH (`qwen_claude_field_theory/closure_2026/fc_kh_terminal/FINAL_REPORT.md` lines 10-11: incurable gradient instability);
PAPER24/25 disformal clock (`STANDING.md` line 340: dead on GW170817);
the acceleration-trigger carrier AT1-AT4 (a rule; `real_research/acceleration_trigger_2026/README.md` line 7).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
