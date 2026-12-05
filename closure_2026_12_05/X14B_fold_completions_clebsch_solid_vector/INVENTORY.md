# X14B inventory: what the record already holds on each proposed fold completion (2026-12-05)

Written before FROZEN_CRITERIA.md and before any script. Read-only survey; no number here is new. Paths are relative to the
repo root; "path:line" points at the line that carries the statement. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. Adopts nothing.

## 0. The theory graded against, and X14

| item | where | what it says |
|---|---|---|
| adopted action, fields, definitions (n = -d tau / Q, A, Pi) | closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:53-61, :77-86 | P lives on the slices orthogonal to n; gamma_L = K L*^2/2, L* = 25 pc as run (floor 21.7 / 22.9 pc); mu_K = 1e9 per Mpc (P9) |
| G0 FAILS: rules 5 and 6 on top of the action | same file :164-188 | "The joint is CLOSED in the member sense" |
| folds unchanged by the blend; weak/shock solutions not graded | same file :235-238 | limit 1 |
| at P9 the K(Q) dust is Jeans-unstable above about 1,300 AU | same file :254-256 | rule 6 keeps it out |
| past breaking the action does not fix the solution | same file :260-263 | limit 6 (jump conditions unchosen) |
| X14 verdict (i): caustics generic; the stiffness is a nonlinear pressure at Mach >= 280; K(Q) inert at the fold scale | rebuild_2026_10_22/X14_caustic_completion/README.md:11-21 | |
| X14 verdict (ii): every completion needs a new scale; C1 survives with beta in [2.0e-6 / 2.2e-6, 1.0e-5] at mu_K = 0.1 | same README:23-35 | window exists only for mu_K <~ 0.22 / 0.21 per Mpc (:61, post-result, no verdict weight) |
| X14 class table (C1-C9, columns P1-P6, FT) | same README:39-49 | C3 FAIL (FT), C5 FAIL (P4 4, P6), C7 FAIL (P4 5, P6, FT) |
| X14 frozen tests P1-P6, FT, SC | rebuild_2026_10_22/X14_caustic_completion/FROZEN_CRITERIA.md:60-93 | FT-COND counts only with the subsonic condition at all five fold locations at a value passing P6(c) |
| X14 machinery (disp, to_Mth, chi, exponent_table, aqual_point, C1 window) | rebuild_2026_10_22/X14_caustic_completion/x14_caustic_completion.py:107-143, :431-436, :497-515, :573-603 | copied (not imported: importing runs X14 and overwrites its outputs) |
| C1 PPN unchanged (X15); growth overshoot at k >~ 1-3 h/Mpc (X17) | X14 README:145-146 | |
| C1 at P9 already flagged: "window needs mu <= 0.2245 / 0.2138 per Mpc" | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:13 | CPF1 A3, FAILS AT H2 |

## 1. Per proposal

### C10, a Clebsch clock (n ~ d tau + alpha d beta)
- **No lane on the record grades a Clebsch clock.** "Clebsch" occurs only as fluid bookkeeping in other contexts:
  rebuild_2026_10_22/H3_jeans_control/README.md:87 (a Clebsch Noether energy in a Jeans control),
  sol61_push/cold_wall_source_2026_10_14/REPORT.md:278 ("Clebsch degrees of freedom for vorticity", a remark),
  sol61_push/multicurrent_continuation_2026_10_15/modes/PROOF.md:43-47 (Clebsch labels, not species).
- Nearest graded content:
  - X14 C6 (Gorji's imperfect dust): "foliation vorticity ≡ 0; acceleration = v3s's own J" (X14 README:46; the
    projected curl of n = -N d tau vanishes identically, x14_caustic_completion.py:733-746).
  - "khronon vorticity is 0; matter reaches it only at (v/c)^2" (closure_2026_11_20/SLR1_second_law_requirements/census_A.md:71, DX1).
  - Vortices need a compact phase and one new constant Gamma_1 (rebuild_2026_10_22/DR5_rotation_support_gate/README.md:41).
  - A vorticity selector (FA1 I2) KILLED on both readings (rebuild_2026_10_22/FA1_fresh_action/README.md:16).

### C11, a triplet of comoving scalars (solid / fluid labels)
- **No lane on the record writes the label triplet as the clock.** Nearest:
  - ELA1: the law's halo as an isotropic elastic solid, "ELASTIC SOLID FAILS AT S0 (+S2, B1)"
    (hy4_preview_push/ELA1_elastic_medium/RESULT.md:1, table :12-21). A different hypothesis (the halo itself is the
    solid, the displacement is P), recorded, not reused.
  - A stress-free ordinary solid cannot supply the stiffness operator (core_open_problems_round2_2026_10_20/04_stiffness/report.md:3, :51).
  - CR1: carriers that cross streams carry quanta; irrotational carriers lack crossing
    (rebuild_2026_10_22/CR1_carrier_requirements/README.md:31).

### C7', a dynamical unit vector with a Maxwell term
- X14 C7 (vector / aether): P4 FAIL (5), P5 PASS-WITH-BOUND (c13), P6 FAIL (v4), FT FAIL (X14 README:47;
  x14_caustic_completion.py:765-771). The record's v4 = AeST + gamma_L.
- I1: the stiffness is ILL-POSED where the aether twists; the twist is forced off symmetry
  (rebuild_2026_10_22/I1_gammaL_causality/README.md:3-14; K1 symbol p^4 on every background :30-35; K4 tilted-slice roots
  :53-57; K5 forced twist :59-64).
- M1 trilemma: premises 2 and 4 (rebuild_2026_10_22/M1_trilemma/FROZEN_CRITERIA.md:14-19); "v4 ill-posed where the aether
  twists (I1); FRW runaway (C7)" (rebuild_2026_10_22/Z1_successor_design/README.md:31).
- AeST's own Maxwell term acts on the twist and supplies gamma_F, not gamma_L (covariant_push_2026_10_22/C1_aest_embedding/README.md:69-71).
- AEK1: Einstein-aether kinetic terms on the law's frame: EMPTY; only c14 = 0 healthy, then the frame folds at its centre
  (closure_2026_11_28/AEK1_aether_kinetic_law_frame/RESULT.md:13-36; JCL1 section 3).

### C5', the complex clock with a Mexican hat
- X14 C5 (BR17 complex scalar): P4 FAIL (4), P6 FAIL (needs rho >= 0; Q_nu diverges at the zero crossing), FT PASS-LIT
  (X14 README:45).
- wave_clock covariant: a canonical complex scalar; "The wave mass m is a new scale and the amplitude has independent
  initial data" (closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/covariant/RESULT.md:21); a positive charge reverses
  without a node (:23-49); a smooth field has phase vortices (:51-53); the native E2 has no continuous extension at the
  vacuum jet (:55).
- The wave carrier's mass window is empty on the record's own Jeans line (JCL1 [E11],
  closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:67-68).

### C1 at P9, C1-free (alpha (nabla n)^2) and C1-L (the term tied to the 25 pc screen)
- X14 C1 row and window (X14 README:41, :56-63); CPF1 A3 (above).
- Linear growth overshoot at k >~ 1-3 h/Mpc for every beta in the window (X17, X14 README:146).
- **Does the existing gamma_L F(Pi) already supply it?** The record tested it as a pressure on the charge:
  - X14: "the stiffness is a genuinely nonlinear pressure at Mach ≥ 280" (rebuild_2026_10_22/X14_caustic_completion/README.md:20;
    numbers :91-97, Mach >= 311 / 280, J_* <= 1.3e-5);
  - SHK1 (today): the stiffness-only flow breaks into shocks; "The record has to choose if it wants post-breaking numbers"
    (closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing/RESULT.md:225); proposed limit L5 (:229-231); no cell reads
    BREAKS DOWN (:25).
  - **What differs in the pasted wording:** both lanes used F(Pi) with Pi = div P - P.A (the law's charge). The pasted
    C1-L puts the clock's expansion theta = nabla_m n^m into the stiffness (either as alpha theta^2 with alpha "set by
    gamma_L" or as F(Pi + c theta)). That term is not in the adopted action and was not tested by X14 or SHK1; X14's C1 is
    the same operator with a free coefficient.

## 2. The record's lines the new tests use

| line | where |
|---|---|
| DOF1: 3 per point in every case; Minkowski khronon omega = 0 (Jordan pair), weakly hyperbolic | closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/RESULT.md:77-84, :126-128, :156-159 |
| "One length": the dust's Jeans wavenumber is mu_K at any density | closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:75-76 |
| forest line: c_s <= 13 km/s at z 2 at the mean cold density, i.e. mu >= 17.0 per Mpc | closure_2026_11_28/FLH1_field_law_cold_part_not_gathering/RESULT.md:110 |
| 24 completions of the clock past the fold tried | closure_2026_11_21/CPF1_clock_past_the_fold/INVENTORY.md:58 |
| X57 (b): a retarded nonlocal operator quadratic in shear or vorticity: not excluded, not derived | rebuild_2026_10_22/X57_exclusion_mechanism/README.md:132-134 |

## 3. Not blind

I have read every file above and X14's numbers. Before freezing I made hand estimates (no script), listed in
FROZEN_CRITERIA.md section 0.
