# KFR1 inventory: every statement about the clock's frame found in the record, and the frame each gate row used

Criteria `FROZEN_CRITERIA.md` (2ed41bbd0e). Read 2026-12-04 in the working tree. Start: MVS2 REVIEW section 3; then
grep over `*.md` for "at rest in the khronon frame", "khronon frame", "cosmic frame", "own clock", "Milky Way's clock",
"host frame", "irrotational", "hypersurface-orthogonal" (excluded folders not read). Quotes are short. Labels: own =
F-own, gal = F-gal (moving through the host's clock), cos = F-cos (cosmic / CMB frame), kin = a kinematic or action
statement bearing on the question. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Adopts nothing.

## A. Statements about the frame

| # | path:line | short quote | label |
|---|---|---|---|
| 1 | `finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md:25` | "Still asserted, not shown: ... the Sun is at rest in the khronon frame" | own (asserted) |
| 2 | `rebuild_2026_10_22/V3X_v3s_close_undecided/README.md:164` | "The Sun is at rest in the khronon frame (C6/C8). X15 says a moving Sun does not carry its hedgehog" | own (asserted), with the caveat |
| 3 | `covariant_push_2026_10_22/V3_FULL_PICTURE.md:279` | "hold only for a Sun at rest in the khronon frame" | own (conditional) |
| 4 | `rebuild_2026_10_22/X15_c1_preferred_frame/README.md:52` | "hold for a Sun **at rest in the khronon frame**. For the real, moving Sun at β = 0 they are open" | own (conditional); the real Sun moves |
| 5 | same, `:190-192` | "The β = 0 moving Sun is not solved."; "c₀ = √(γ_Lρ_τ) = √(GM/r), the local circular speed" | kin |
| 6 | same, `:28-31` | "Galaxy statics and dynamics ... intact only while subsonic"; "Subsonic is not guaranteed" | gal needed for galaxies (beta > 0 window) |
| 7 | `rebuild_2026_10_22/X15_c1_preferred_frame/FROZEN_CRITERIA.md:73` | "If the local khronon frame is not the CMB frame the bounds scale as (369/w)²" | cos (bounds), alternative noted |
| 8 | `action_search_2026_11_05/AC15_moving_sun_nonlinear/README.md:18` | "The Sun moves hypersonically through its own Galactic khronon." | gal |
| 9 | same, `:19-20` | "R_A = 2GM/V^2 = 0.037 AU (V = 220 km/s) or 0.013 AU (369 km/s)" | gal and cos speeds both run |
| 10 | same, `:21` | "the wind sweeps the static hedgehog away" | kin (nonlinear, mu_K = 0) |
| 11 | same, `:99` | not graded: "galaxies moving through their own khronon, where the same sweeping would act on the phantom charge" | open at galaxy scale |
| 12 | `closure_2026_11_06/MS3_moving_sun_light/README.md:87` | "PN order, mu_K = 0" (the moving-Sun door; V 220 and 369 cells) | gal / cos speeds |
| 13 | `closure_2026_12_04/JDB1_dust_band_at_p9_consequences/RESULT.md:77` | "a star has no R_3 of its own in the Galaxy" | gal (by rule 6's construction) |
| 14 | `closure_2026_11_06/QX5_cluster_terms/iter_c_khronon_velocity/FROZEN_CRITERIA.md:5` | "The khronon frame u is the cosmic frame." | cos (asserted) |
| 15 | `closure_2026_11_07/NA1_fa1_last_doors/FROZEN_CRITERIA.md:52-53` | "(= the cosmic frame: matter reaches the khronon only at (v/c)^2, DX1 D1, so the khronon is not dragged)" | cos (argued from the matter coupling) |
| 16 | `closure_2026_11_06/DX1_disc_only_exclusion/ANALYSIS.md:12-13` | "Matter is minimally coupled"; "Nothing in v3s or AC2q couples u_matter to n^m or P^m directly." | kin (the premise of 15) |
| 17 | same, `:60` | "KD1's fluid is irrotational and static once settled." | gal (captured dust at rest in the host) |
| 18 | `closure_2026_11_30/XFI1_moving_isolated_dwarf/FROZEN_CRITERIA.md:62` | "No host: x_e = 0, the far field is the cosmic frame" | cos (boundary condition for an isolated body) |
| 19 | `closure_2026_12_03/ARA3_action_search_all_gates/FROZEN_CRITERIA.md:96-97` | "The Sun and the wide binaries move through the cosmic frame" | cos |
| 20 | `closure_2026_12_03/ARA3_action_search_all_gates/famN_khronon_nonstationary/RESULT.md:1` | "bulk motion of the Sun and of every wide binary through the khronon (at least 220 km/s" | gal / cos speeds |
| 21 | `closure_2026_12_03/ARA2_bare_law_relativistic_action/README.md:12` | "The first two points hold for a system at rest in the clock frame." | own (conditional) |
| 22 | `closure_2026_12_03/CLOSING_STATEMENT.md:45` | "at rest in the clock frame it fails ...; in motion (Sun at >= 220 km/s) its own equations strip the boost" | own and gal side by side |
| 23 | `rebuild_2026_10_22/H5_v3s_lobe_growth/FROZEN_CRITERIA.md:21` | "holds in exactly one frame, the khronon's rest frame" | kin |
| 24 | same, `:63` | "khronon fluid stays in the host frame, with velocity relative to the system −V + δv" | gal (satellites in a host) |
| 25 | `closure_2026_12_04/MVS1_moving_sources_at_p9/FROZEN_CRITERIA.md:39` | "The khronon is assumed at rest in the Milky Way's static frame (a potential flow cannot" co-rotate) | gal (assumed) |
| 26 | `closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md:139-141` | F-own and F-R3 carried as two readings | own / gal |
| 27 | `closure_2026_12_04/G9P1_preferred_frame_gate_hypotheses/RESULT.md:32-33` | "the comparison assumes form B's khronon frame is the CMB frame" | cos (for the published bounds) |
| 28 | same, `:119` | "It needs no assumption that the Sun is at rest in the khronon frame (FN1:25)." | none needed (G9, linear) |
| 29 | same, `:135-136` | "A moving Sun carries no hedgehog at linear order." | kin |
| 30 | `closure_2026_12_04/GTL3_every_passing_row_in_lean/LEDGER.md:94` | "The Sun at rest in the khronon frame is asserted (FN1 decision:25)" | own (asserted) |
| 31 | `closure_2026_12_04/KSC1_khronon_strong_coupling_scale/RESULT.md:129-136` (as quoted in MVS1 INVENTORY:60) | "The khronon's response to orbital motion is therefore beyond linear order" | kin |
| 32 | `rebuild_2026_10_22/FA1_fresh_action/PHASE1_IDEAS.md:130` | "FRW: comoving matter at rest in the khronon frame by construction." | cos (homogeneous background) |
| 33 | `campaign_fresh_gravity/CFG312_lapse_condition_W/README.md:64` | "A star at rest in the khronon frame" | own (a stated case) |
| 34 | `closure_2026_11_13/CJ1_candidate_completion/COMPLETED_FORM.md:24-27` | rule 3 "Where the clock free-falls with the expansion the charge is cold dust"; rule 4 "Where the clock stands still around baryons its own equations give the law" | gal inside slow systems (rule 4), falling clock outside (rule 3) |
| 35 | same, `:126-128` | "How a falling clock becomes a standing one. Rule 6 here says where each layout holds; it is a rule, not an equation." | NOT DERIVED in the record |
| 36 | `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md:67` | "the Milky Way's rows to 82 kpc, the" wide-binary row and the sealed curve "lie inside it" | the Sun, binaries, G12 inside the Milky Way's R_3 |
| 37 | `STANDING.md:820-822` | "A gradient frame is hypersurface-orthogonal, so $\omega_{\mu\nu}=0$"; "nothing but potential flow" | kin (exact) |
| 38 | `astra_goal_2026_11_05/AZ37_moving_sun/README.md:11-15` | exact branch "P=0, Q=1 and a geodesic hypersurface-orthogonal khronon"; "not a determination of the actual Galactic initial/boundary conditions" | kin (nonlinear moving branch exists) |
| 39 | `research_closure_2026_11_10/DT2_response_audit/moving_clock.md:155-160` | "Therefore `v=0` wherever N>0"; exception: "an incoming wind on one side and outgoing wind on the other" | kin (isolated stationary: static; a wind is the stated exception) |
| 40 | `covariant_push_2026_10_22/C5_health/README.md:20` | "It passes criterion B (global time)" | kin (single-valued time function) |
| 41 | `cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md:13-15` | "V3S-REST (static hedgehog ...)"; "V3S-MOVE (X15: at β = 0 a moving binary carries no hedgehog): γ_r ≡ 1" | own and gal / cos branches |
| 42 | `closure_2026_12_04/MVS2_moving_sources_independent_review/REVIEW.md:76-95` | the three statements "never reconciled for the adopted form" | the question |

No file in the record derives the frame at the Sun from the action. Items 37-40 are the action-level facts this lane
builds on; items 14-15 and 18-19 state F-cos as an assumption or argue it from the matter coupling (item 16); item 1
states F-own as an assertion; items 8, 13, 24, 25 state or assume F-gal.

## B. The frame each gate row's deciding number used

| row | word (TABLE) | deciding number | where computed (path:line) | frame used | beside it in the record |
|---|---|---|---|---|---|
| G1 | PASSES | max Q2 1.9e-34 s^-2, 3.6e-8 of Park's line, L* 24 pc | TABLE:40; `covariant_push_2026_10_22/C6_literal_cassini/README.md:40`, `:103` "It is O(ε) and static, in a uniform Galactic field." | **own** (the Sun at rest in the clock, the Galactic field entering only as a uniform external field) | moving Sun (MS3 / AC15, mu_K = 0, V 220 and 369): Cassini <= 0.063 of the line (TABLE:40; MS3 README:47); P9 wake Q_eff 8.5e-33 / 9.8e-33 s^-2 (MVS1 RESULT:12; MVS2 REVIEW:37) |
| G2 | FAILS | gamma_v - 1 = 8.1e-6 at 20 kAU, L* 24 pc | TABLE:41; C6 README:47; CQ2 SEALED_PREDICTION:13 (V3S-REST) | **own** (static hedgehog; binary at rest in its own clock) | V3S-MOVE gamma_r = 1 exactly (CQ2 :15): any w != 0, galactic or cosmic |
| G3 | PASSES | gamma - 1 <= 9.8e-14 / 1.3e-13 (V3W); Mars 0.173 at L* 24 pc | TABLE:42; `rebuild_2026_10_22/V3W_v3s_weak_spots/README.md:20`; C6 README:45 | **own** (static, O(GM); the hedgehog GM/L*^2 at rest) | moving Sun: Mars at most 0.617 (TABLE:42; MS3 README:42, worst cell V 220, alt, L* 24.6); P9 with mu_K in the operator: MOTION NOT TESTED, bracket 3e-5 / 4e-5 to 43 / 49 (MVS2 REVIEW:58-62) |
| G6 | PASSES | L* floor 21.68 / 22.85 pc | TABLE:45; `doors_push_2026_10_22/D10_native_Lstar/README.md:8-9` "Each cluster is a Plummer sphere at its own R_GC." | **own** (each cluster at rest in its own clock, in the Galaxy's static field) | moving through the Milky Way's clock: boost not carried, sigma excess <= 4.4e-4 (MVS1 RESULT:15-18) |
| G9 | PASSES | alpha1 = alpha2 = 0 at PPN order, beta = 0 | TABLE:51; `rebuild_2026_10_22/AX1_action_for_law/v3s/README.md:12`; G9P1 RESULT:101 | **none needed** (G9P1 RESULT:119); the published bounds are stated in the CMB frame (G9P1 RESULT:32-33; X15 FROZEN:73) | the leaf-tilt line (1.7e-7 of the bound, C8 README:73-75) used a hedgehog at rest (**own**); G9P1 RESULT:137-138: nothing to act on in the moving solution |
| G12 | PASSES | MWB1 NOT DIAGNOSTIC; LFL1 LEVEL | TABLE:62; FORM6:67 | **galactic** (the law's static field of the Milky Way inside its R_3: the clock standing around the Galaxy's baryons, rule 4 / rule 6; no stellar frame enters) | none; AC15 README:99 lists galaxies moving through their own clock as not graded |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
