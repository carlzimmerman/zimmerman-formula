# PNF1 part SPN1 — does the spine note say what the Lean says?

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Reader: one of three PNF1 readers, working alone. Criteria: `FROZEN_CRITERIA.md` (this folder).

## Input

- `closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_spine_note_2026.tex` (342 lines)
  SHA-256 `2c05837571a0aaa7b68e4e28193eaf7cdccb3e7f16704af222ed7ad89a381e67`
- `closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_facts_macros.tex`
  SHA-256 `e4940fb24e49d165f2d43aa85c62f10da48f673508be9b2b79e66b514bc48ba8`
- These working files are the kit as restored after the re-pin (commit 54ee333cc6; `\factpin` = 5c381e3395; the kit
  files at commit 5c381e3395 itself still carried the first pin d81b1ee07f, so the restored files were read, not
  `git show 5c381e3395:` of the kit). `git status` shows both files clean.
- Spine at the pin: `git show 5c381e3395:closure_2026_12_10/DRV1_derivation_spine/SPINE.md` (and POSTULATES.md,
  DEPARTURES.md at the pin).
- Lean at the pin: `git diff --stat 5c381e3395 origin/main` over `fable_independent_2026/lean_2026/{DRV1,ELV1,ELV2,PNX1}`
  shows only new files (insertions, no edits to any cited file), so every cited declaration was read in the working
  tree, which equals the pin for those files. Paths below are relative to `fable_independent_2026/lean_2026/`.
- NVA1 tables: `closure_2026_12_11/NVA1_nonvacuity_audit/` (VERDICT.md, NVA1_SPINE_PATCH.md, NVA1_A1/A2/B/C/D.md).

Confidence marks: H high, M medium, L low (how sure I am that the verdict is right).

## Table of entries

| # | line | claim (note's words, short) | Lean declaration(s) (file:line) | Lean statement in brief | verdict | gap or note | NVA1 |
|---|---|---|---|---|---|---|---|
| 1 | 11 | title: "A Machine-Checked Derivation Spine ... What Is Proved, What Is Postulated, What Is Fitted" | the spine as a whole | see the rows below | FAITHFUL (M) | qualified in the title itself; see headline section | - |
| 2 | 20-21 | "Each step carries one word, checked in the Lean proof assistant with the Mathlib library and no physics axiom" | all rows; `*_axioms.out` | postulates are structure fields / hypotheses; no `axiom` | FAITHFUL (M) | postulate rows carry a word, not a proof; the abstract says so in the next lines | - |
| 3 | 21-23 | counts 26 PROVED / 5 PARTIAL / 2 POSTULATE / 1 FITTED | SPINE.md words | tally | NOT A LEAN CLAIM | - | - |
| 4 | 23-25 | "The law is derived, not assumed: from the action's static Lagrangian, in spherical symmetry, the law nu ... follows" | `ELV1.law_of_stationary` (ELV1/Radial.lean:204), `ELV1.staticSphereOfStationary` (:217), `StaticSphere.law` (DRV1/Spine.lean:126) | radial action int r^2 [Lrad(phi') + rho phi] stationary on every [a, b] in (0, inf), phi' > 0, phi'' continuous, rho continuous, g_N = G M/r^2, M' = 4 pi r^2 rho, r^2(mu g - g_N) -> 0 at 0+ => phi' = nu(g_N/a0) g_N for r > 0 | FAITHFUL (M) | the radial functional is written as a definition (the spherical reduction of the 3-D density), not derived from the 3-D integral; the 3-D link is at the level of the equation (`ELV1.D3.spherical_consistency`, ELV1/Spherical3.lean:120). g > 0 and regularity (P4) are hypotheses; P4 is named a postulate in the spine, not in this sentence | WITNESSED (C rows 14, 32, 34) |
| 5 | 25-26 | "The three-dimensional field equation is the action's Euler-Lagrange equation on any bounded open region, field nulls included" | `ELV1.D3.formB_stationaryU_iff` (ELV1/Domain3.lean:268), `ELV1.D3.formB_weakU_iff` (:288) | U open, bounded; phi C^2 on all of R^(n+1); rho continuous on closure U: StationaryU (C^1 compactly supported tests in U) of int_U [L(abs grad phi^2) + rho phi] iff div(mu grad phi) = 4 pi G rho on U | FAITHFUL (H) | C^2 on all of space stated at lines 153 and 177-178 | WITNESSED (C 8, 9) |
| 6 | 26 | "on boxes with Dirichlet data it has at most one solution" | `ELV2.formB_weak_unique` (ELV2/Unique.lean:265), `ELV2.formB_strong_unique` (:276) | box, phi1, phi2 C^1, weak (or strong with C^1 flux) solutions with equal boundary values coincide on the closed box | FAITHFUL (H) | "solutions below C^1" is in the residual (line 191) | WITNESSED (C 38, 39) |
| 7 | 26 | "the first of QUMOND's two Poisson solves is proved on all of space" | `Newton.newton_poisson` (DRV1/Newton.lean:631), `Newton.poisson_unique_decaying` (:717) | rho C^2 with compact support: newtonPot is C^2, lap = 4 pi G rho everywhere; unique among C^2 decaying solutions | FAITHFUL (H) | density class stated at line 198 | WITNESSED (A1 44, 48) |
| 8 | 26-28 | PN field equations of the covariant action "derived by computer algebra" are Einstein's; gamma = beta = 1, alpha1 = alpha2 = 0 | PNX1 (sympy) | said to be computer algebra | NOT A LEAN CLAIM | - | - |
| 9 | 29-30 | the curl term is small on the graded rows | HLZ1 numerics | - | NOT A LEAN CLAIM | - | - |
| 10 | 31-32 | three constants fitted; 12 closures fix none | BST1 (python only) | - | NOT A LEAN CLAIM | - | - |
| 11 | 32-33 | "Every open gap is named." | - | meta-claim | NOT A LEAN CLAIM | false as printed: the Background restriction (entries 56, 58) and the all-time restriction of the Einstein route of S9 (entries 45, 77) are gaps the note does not name; see headline | - |
| 12 | 42-45 | definition of PROVED / PROVED (PARTIAL) / POSTULATE | - | definition | NOT A LEAN CLAIM | - | - |
| 13 | 50 | overall word SPINE PARTIAL | SPINE.md | word | NOT A LEAN CLAIM | - | - |
| 14 | 54-55 | static Lagrangian (a0^2/8 pi G) F(abs grad phi^2/a0^2), F(s) = s - 2 sqrt s + 2 log(1 + sqrt s); postulate P1 | `DRV1.F`; `ELV1.D3` LB (Domain3.lean:271) | definition | FAITHFUL (H) | stated as postulate | - |
| 15 | 55-62 | "Everything downstream of it is a theorem:" then a display: mu = F'(x^2) = x/(1+x), the field equation, the law, nu, **and a0 = kappa c sqrt(G rho_DE)** | `Law.muB_eq_Fprime`, field equation (entry 5), law (entry 4); for the tie: `Scale.a0tie` (DRV1/Scale.lean:76, a definition), `Scale.dim_unique` (:68) | the tie is the definition a0tie = kappa c sqrt(G rho); its form is postulate P5 (monomial), its kappa P6, its rho P7 (POSTULATES.md); only the exponents of a monomial are proved | STRONGER IN PROSE (M) | the display puts the tie under "Everything downstream of it is a theorem"; the tie is not downstream of F and is three postulates (P5 monomial form, P6 kappa, P7 footing). Line 262 names kappa as P6; the monomial form and the footing choice are nowhere called postulates in the note | A1 52-62 PARAMETERS ONLY |
| 16 | 64-65 | "the Gauss step and the inversion give the law from the field equation, so nu is DERIVED from the action in spherical symmetry; the form of F is the postulate" | `Field.gauss_form` (DRV1/Field.lean:37), `Field.spherical_law` (:73), `Law.law_iff_nu` | P-EL, P-matter, M', regularity => mu g = g_N => g = nu(g_N/a0) g_N (g, g_N > 0) | FAITHFUL (H) | - | WITNESSED (A1 2, 3) |
| 17 | 65-67 | limits 1 <= nu <= 1 + 1/y, nu sqrt y -> 1, BTFR (r g)^2 -> G M a0 on either footing | `Law.nuB_ge_one`, `Law.nuB_newton_bound`, `Law.nuB_deep`, `Scale.btfr`, `FormB.btfr_limit` (DRV1/Spine.lean:83) | y > 0; point mass M > 0 | FAITHFUL (H) | BTFR is for a point mass | PARAMETERS ONLY / WITNESSED |
| 18 | 71 | "Units fix the exponents of the tie" | `Scale.dim_unique` (DRV1/Scale.lean:68) | for rationals: the three dimension equations iff (1, 1/2, 1/2) | FAITHFUL (M) | the monomial premise (P5) is implicit in "exponents"; the unit equations are typed in, not derived | NO HYPOTHESES |
| 19 | 71-72 | alt footing a0 = c H0/(2 sqrt(8 pi/3)), 5.7888 < Z < 5.7889 proved from Mathlib's bounds on pi | `Scale.a0_alt_footing` (:110), `Scale.Z_bounds` (:92) | kappa = 1/2, G, H > 0; `Real.pi_gt_d6`, `pi_lt_d6` | FAITHFUL (H) | - | PARAMETERS ONLY / NO HYPOTHESES |
| 20 | 73 | "The two footings' ratio is sqrt(Omega_L) for every kappa > 0" | `Scale.footing_ratio` (:130) | kappa, c, G, H > 0, Omega_L >= 0 | FAITHFUL (H) | - | PARAMETERS ONLY |
| 21 | 73 | "kappa is a0/(c sqrt(G rho)) and nothing fixes it" | `Scale.kappa_of_a0` (:149) | kappa = a0tie kappa c G rho/(c sqrt(G rho)) (an identity, true by unfolding) | STRONGER IN PROSE (L) | "nothing fixes it" is not a Lean statement: the theorem is the inverse identity, which holds for every kappa and says nothing about whether anything fixes kappa. The reading rests on the theorems being stated for any kappa and on a mutation twin (line 263), not on this theorem | PARAMETERS ONLY |
| 22 | 73-74 | footings imply H0 = 67.40, Omega_L = 0.6847 | regressions (python) | - | NOT A LEAN CLAIM | - | - |
| 23 | 74 | spherical phantom density "never negative where rho >= 0" | `Phantom.phantom_density_nonneg` (DRV1/Phantom.lean:98), `StaticSphere.phantom` | G, a0, r, y > 0, rho >= 0 => rho_ph >= 0 | FAITHFUL (H) | - | PARAMETERS ONLY / WITNESSED |
| 24 | 76-78 | 16 postulates; after the variation and the Bianchi step became theorems, 15 remain in the spherical, FRW, bounded-region scope | POSTULATES.md; `ELV1.FRW.lambda_rho_const` / `lambda_const_of_einstein` | P8 from P8' by either route | FAITHFUL (L) | count; the Bianchi route's restriction is entry 77 | - |
| 25 | 83-84 | "Every PROVED word is a Lean 4 theorem over Mathlib's real numbers" | all PROVED rows | - | FAITHFUL (M) | S12c's alpha derivation is sympy; said at lines 213-219 and 309-310 | - |
| 26 | 84-85 | no physics premise is a Lean axiom; postulates are structure fields or hypotheses | `DRV1.FormB`, `StaticSphere`, `Background` (DRV1/Spine.lean) | structures with Prop fields | FAITHFUL (H) | source scan: 0 `axiom` code lines | - |
| 27 | 85-86 | "three explicit instances (a placeholder witness, a point mass whose field is the law, and de Sitter) show that the postulate set is not vacuous" | `FormB.consistent` (Spine.lean:93), `StaticSphere.pointMass` (:159), `Background.exists_bg` (:235) | each structure is inhabited: placeholder numbers; point mass with rho = 0; de Sitter with n = 0 | FAITHFUL (M) | literally true and the instances are named; the note does not say that the Background structure has NO member with baryons and rho_L >= 0 (NVA1), which bears on entries 56 and 58 | NO HYPOTHESES / PARAMETERS ONLY; Background: no member with matter and rho_L >= 0 (`NVA1.A2.empty_bg_matter_lambda`); restriction NOT stated |
| 28 | 86-88 | `#print axioms`: 309 of 309 DRV1, 38 of 38 cross-library, 31 ELV1, 38/38 ELV2, 12/12 PNX1 | `*_axioms.out` | record files | FAITHFUL (L) | counts not re-run here | - |
| 29 | 88 | "There is no sorry and no native_decide" | DRV1, ELV1, ELV2, PNX1 sources | source scan | FAITHFUL (M) | grep over the four folders: 0 code-line hits | - |
| 30 | 90-95 | mutation twins and symbolic regressions | runs | - | NOT A LEAN CLAIM | process | - |
| 31 | 114 | S1 "the postulate set is consistent (three explicit instances)" PROVED | as entry 27 | as entry 27 | FAITHFUL (M) | as entry 27 | as entry 27 |
| 32 | 115 | S2a radial density's derivative is mu(g/a0) g/4 pi G | `Law.flux_from_F` (DRV1/Law.lean:72) | G, a0, g > 0 | FAITHFUL (H) | - | PARAMETERS ONLY |
| 33 | 116 | S2b field equation is the action's EL equation (spherical; 3-D on any bounded open region) PROVED (PARTIAL) | ELV1 radial and D3 theorems (entries 4, 5) | as entries 4, 5 | FAITHFUL (H) | residual lines 153-154 | WITNESSED |
| 34 | 117 | S2c spherical Gauss step mu(g/a0) g = g_N | `Field.gauss_flux_deriv` (:26), `Field.gauss_form` (:37) | P-EL, P-matter, M', regularity | FAITHFUL (H) | - | WITNESSED |
| 35 | 118 | S3 F'(x^2) = mu(x) = x/(1+x) | `Law.F_hasDeriv` (:50), `Law.muB_eq_Fprime` (:67) | x > 0 | FAITHFUL (H) | - | PARAMETERS ONLY |
| 36 | 119 | S4 inversion to the law; nu derived in spherical symmetry | `Law.muB_inv_iff`, `nuB_root`, `law_iff_nu`, `gauss_iff_law`, `Field.spherical_law`, `ELV1.law_of_stationary` | as entries 4, 16 | FAITHFUL (H) | - | PARAMETERS ONLY / WITNESSED |
| 37 | 120 | S5 Newtonian limit; 0 <= g - g_N <= a0 | `Law.newton_excess` (:201), `StaticSphere.newton_limit` (Spine.lean:134) | a0, g_N > 0 | FAITHFUL (H) | - | PARAMETERS ONLY / WITNESSED |
| 38 | 121 | S6 deep limit nu sqrt y -> 1 | `Law.nuB_deep` (:222), `nuB_mul_sqrt`, `deep_form` | - | FAITHFUL (H) | - | NO HYPOTHESES |
| 39 | 122 | S7 BTFR on either footing | `Scale.btfr`, `btfr_tied`, `FormB.btfr_limit` | point mass | FAITHFUL (H) | - | PARAMETERS ONLY / WITNESSED |
| 40 | 123 | S8a units fix the tie's exponents | `Scale.dim_unique` | as entry 18 | FAITHFUL (M) | as entry 18 | NO HYPOTHESES |
| 41 | 124 | S8b a0 alt footing in closed form | `Scale.a0_alt_general`, `a0_alt_footing`, `Zfoot_eq`, `Z_bounds`, `FormB.a0_alt_value` | kappa = 1/2 | FAITHFUL (H) | - | PARAMETERS ONLY |
| 42 | 125 | S8c canonical footing; ratio sqrt(Omega_L) | `Scale.a0_canonical_*`, `footing_ratio`, `FormB.footings_ratio` | Omega_L >= 0 | FAITHFUL (H) | - | PARAMETERS ONLY |
| 43 | 126 | S8d a0 written through Lambda | `Scale.a0_lambda_form` (:139) | kappa = 1/2, rho = Lambda c^2/(8 pi G) | FAITHFUL (H) | - | PARAMETERS ONLY |
| 44 | 127 | S8e "kappa = a0/(c sqrt(G rho)): nothing fixes its value" PROVED | `Scale.kappa_of_a0` | as entry 21 | STRONGER IN PROSE (L) | as entry 21 | PARAMETERS ONLY |
| 45 | 128 | S9 "a0 constant in time (Bianchi step on flat FRW)" PROVED | `Scale.rho_const_of_bianchi`, `Scale.a0_const`; `ELV1.FRW.lambda_rho_const` (ELV1/FRW.lean:182), `lambda_a0_const` (:193); `ELV1.FRW.bianchi_frw` (ELV1/Bianchi.lean:152), `conservation_of_einstein` (:163), `lambda_const_of_einstein` (:175), `a0_const_of_einstein` (:193) | route 1: a > 0 at every real t, Lambda conserved on its own (p = -rho) => rho constant (no Friedmann hypothesis). Route 2 (the Bianchi route): a > 0 at every real t and G^{mu nu} = k T^{mu nu} at every point (so 3 (a'/a)^2 = k (rho_L + rho_m) for all real t), rest conserved => rho_L constant | STRONGER IN PROSE (M) | the row's words name the Bianchi step. Its Lean statement (route 2) asks a(t) > 0 and Einstein's equation at every real t. With k > 0, a conserved dust rest rho_m = rho_m0/a^3 > 0 and rho_L >= 0, this is the Friedmann system NVA1 proved has no such solution on the whole line (the big bang); with k < 0 the 00 equation forces non-positive total density. So the Bianchi-route theorem says nothing about a universe with matter. Not stated in the note. Route 1 carries the conclusion with no such restriction, but only by assuming Lambda is conserved on its own (P8' first branch), which the note does not say. My reasoning, not a Lean proof; NVA1 did not grade this restriction | C 15, 20, 22-24 WITNESSED (witness a = cosh t with a rest density negative at t = 0; NVA1 did not test the matter case); restriction NOT stated |
| 46 | 129 | S10a phantom mass (nu - 1) M >= 0 | `Phantom.phantom_point`, `phantom_point_nonneg` (DRV1/Phantom.lean:29, 32) | y > 0, M >= 0 | FAITHFUL (H) | - | NO HYPOTHESES / PARAMETERS ONLY |
| 47 | 130 | S10b spherical phantom density | `Phantom.phantom_density` (:55), `StaticSphere.phantom` | M' = 4 pi r^2 rho, M > 0 | FAITHFUL (H) | - | WITNESSED |
| 48 | 131 | S10c phantom density >= 0 where rho >= 0 (spherical) | `Phantom.phantom_density_nonneg` | as entry 23 | FAITHFUL (H) | - | PARAMETERS ONLY |
| 49 | 132 | S10c-disc slab and cylinder exact, disc phantom's sign condition, projection form of QUMOND; uniqueness on boxes PROVED (PARTIAL) | `Disc.slab_exact` (DRV1/Disc.lean:40), `cylinder_exact` (:49), `phantom_identity3`, `phantom_density3`, `phantom_negative_iff` (:85), `qumond_projection` (:100); ELV2; Newton; Split; Solve2; Assemble | slab: g' = (nu g_N)', g(0) = g_N(0) = 0 => g = nu g_N; cylinder likewise; sign: hard-coded vacuum expression; projection: abstract Hilbert-space projection given g in K and u - g perpendicular to K | FAITHFUL (M) | the sign condition is the vacuum one (not said in the row; the spine says it); that QUMOND's field IS the projection of nu g_N is the Helmholtz identification, which the note states is NOT FORMALIZED (lines 239-241); residual lines 155-161 | WITNESSED / PARAMETERS ONLY (`phantom_negative_iff` hard-codes the vacuum terms) |
| 50 | 133 | S11a lensing equals dynamics under no slip; lensing mass M + M_ph | `Lensing.lensing_equals_dynamics` (DRV1/Lensing.lean:21), `lensing_accel_is_law` (:24), `lensing_mass` (:28), `StaticSphere.lensing` | Phi = Psi => algebra | FAITHFUL (M) | P-lensing (light bends by grad(Phi + Psi)) is a literature premise, not in Lean; the row's "under no slip" names the Lean hypothesis | PARAMETERS ONLY |
| 51 | 134 | S11b conformal factor cancels from Phi + Psi; null cone kept | `Lensing.conformal_linear`, `conformal_cancel`, `null_cone_conformal` | algebra | FAITHFUL (H) | - | NO HYPOTHESES / PARAMETERS ONLY |
| 52 | 135 | S12a Solar System relative excess <= a0/g_N | `Solar.newton_relative` (DRV1/Solar.lean:20) | a0, g_N > 0 | FAITHFUL (H) | - | PARAMETERS ONLY |
| 53 | 136 | S12b the screen (P14) POSTULATE | `P14Screen` (DRV1/Rules.lean:24) | structure | NOT A LEAN CLAIM | postulate row | WITNESSED |
| 54 | 137 | S12c aether parameters alpha1, alpha2, c_T PROVED | `Solar.alpha1_clock` (:40), `alpha2_clock`, `alpha2_zero_locus`, `cT_clock` (:69); `PNX1.khronon_alpha2_eq_closed`, `khronon_vs_km3`, `fj_undefined_at_action`, `derived_zero_at_c14_zero` (PNX1/Extract.lean) | algebra on the Foster-Jacobson formulas (definitions) and on sympy-derived expressions typed in; `cT_clock` is 1/(1 - (K_B + -K_B)) = 1 | FAITHFUL (M) | the derivation is sympy (lines 213-219, 309-310); c_T rests on the literature formula P13 (lines 289-290) | PARAMETERS ONLY / NO HYPOTHESES |
| 55 | 138 | S12d gamma = beta = 1 from derived field equations PROVED (PARTIAL) | `PPN.*`, `PNDerive.*` incl. `PNDerive.coeff2_zero` (DRV1/PNDerive.lean:240), `PNX1.static_ppn_unique` | beta_one takes eqN = eqZ = 0 at gamma = 1 as hypotheses; PNDerive derives them from the ADM density; PNX1 checks sympy coefficient equations | FAITHFUL (M) | residual lines 162-165 say the covariant variation is computer algebra, not Lean. The row cites `coeff2_zero`, which NVA1 found DEGENERATE but unused; the note does not name it, so no sentence rests on it | `coeff2_zero` DEGENERATE (unused); rest PARAMETERS ONLY / WITNESSED |
| 56 | 139 | S13a "a conserved current dilutes as cold dust" PROVED | `Cosmo.conserved_comoving` (DRV1/Cosmo.lean:23), `Background.dust` (DRV1/Spine.lean:220) | conserved_comoving: a > 0 at every real t, n' = -3 (a'/a) n at every t => n a^3 constant (no Friedmann hypothesis). Background.dust: the same for a member of `Background G H0 X` (a > 0 at every real t, Friedmann H^2 = (8 pi G/3)((1 + X) n + rho_L) at every t) | STRONGER IN PROSE (L-M) | the spine's top theorem for the step inside the postulate structure is `Background.dust`, whose class has no member with baryons and rho_L >= 0 (NVA1); the note nowhere states that restriction. Caveat for the lead: `conserved_comoving` alone has no Friedmann hypothesis, holds e.g. for a = e^t, and carries the row's words; read through it alone the row is FAITHFUL. The verdict rests on the row presenting the step as a step of the background structure | `Background.dust` WITNESSED only by a static member with rho_L < 0 (`bgStatic`); no member with matter and rho_L >= 0; restriction NOT stated |
| 57 | 140 | S13b "the clock sector's background energy and stress" PROVED | `Cosmo.frw_dust_QX17B` (:40), `ac2q_frw_stress_zero` (:47), `Y_gating` (:52) | ring identities on expressions copied from QX17B and L297 (e.g. -(Q^2)^2/2 + Q^4/2 = 0) | STRONGER IN PROSE (L) | the energy and stress expressions are not derived in Lean from the clock action; the Lean re-checks the algebra of cited expressions. POSTULATES.md calls the no-stress statement "Supported, not derived" (P10). The note does not say the expressions are cited | NO HYPOTHESES / PARAMETERS ONLY |
| 58 | 141 | S13c "expansion rate with the cold share" PROVED | `Cosmo.friedmann_share` (:57), `Cosmo.omega_m_share` (:66), `Background.expansion` (Spine.lean:227) | friedmann_share: if H^2 = (8 pi G/3)(rho_b0/a^3 + X rho_b0/a^3 + rho_L) at one instant then H^2/H0^2 = (1 + X) Omega_b/a^3 + Omega_L (a rewrite). Background.expansion: the same for a member of `Background` at every t | STRONGER IN PROSE (M) | the expansion history of a universe with baryons and rho_L >= 0 is not in any Lean class: `Background` has no such member (NVA1). `friedmann_share` is a one-instant algebraic rewrite of the postulated Friedmann equation P10 with the dilution inserted, not an expansion history. Not stated in the note | `Background.expansion` WITNESSED only by `bgStatic` (rho_L < 0); no member with matter and rho_L >= 0; restriction NOT stated |
| 59 | 142 | S13d early-universe perturbations reduce to the cold-dust equations PROVED (PARTIAL) | `Perturb.*`, `Hierarchy.*` | parameter-setting identities at w = c_s^2 = eps = 0 | FAITHFUL (M) | residual lines 166-167 (literature form of the equations; CLASS numerics); NVA1 notes `cold_moments_frozen` holds because the clock velocity is defined as 0 | NO HYPOTHESES / PARAMETERS ONLY / WITNESSED |
| 60 | 143 | S14a "static-law health: no ghost, ellipticity, QUMOND well posed" PROVED | `Law.F_prime_pos` (:245), `Law.ellipticity` (:249), `Law.ynu_deriv_gt_one` (:283), `Law.nuB_deriv_neg` (:308) | scalar inequalities: F' > 0, (x mu)' > 0, (y nu)' > 1, nu' < 0 for positive arguments | STRONGER IN PROSE (L-M) | "QUMOND well posed" names a PDE property (existence, uniqueness, continuous dependence); the Lean is the scalar inequality (y nu)' > 1. The note itself says the classical second solve does not exist (line 204) and that existence on all of space is weak only; no Lean theorem states QUMOND well-posedness | PARAMETERS ONLY |
| 61 | 144 | S14b clock and light-cone health PROVED (PARTIAL) | `Health.*`, `Scalar.*`, `G8b.H2N5.*` | finite-dimensional and algebraic statements | FAITHFUL (M) | residual lines 168-170. At the pin the row does not cite `ELV1.D3.MorawetzIntegration` (NVA1 DEGENERATE; entered later) | PARAMETERS ONLY / WITNESSED |
| 62 | 145 | S15 "counted once: total mass is one plus the share times the baryons" PROVED | `Cosmo.counted_once` (:69), `counted_once_value` (:75), `FormB.hot_baryon_fraction` (Spine.lean:89) | Mb + X Mb = (1 + X) Mb and Mb/(Mb + X Mb) = 1/(1 + X); 1/(1 + 541/100) = 100/641 | STRONGER IN PROSE (L-M) | the statement is postulate P15 (rule 5, "a rule, not a solution of the action", POSTULATES.md); the Lean is the ring identity. The note never names P15 or rule 5, and the abstract (lines 22-23) lists only the screen and the joint rule as postulates the action does not derive | PARAMETERS ONLY / NO HYPOTHESES |
| 63 | 146 | S16 rule 6 (P16) POSTULATE | `P16Joint` (DRV1/Rules.lean:58) | structure | NOT A LEAN CLAIM | postulate row | WITNESSED |
| 64 | 147 | S17 the screen length L* POSTULATE-FITTED | `FormB.Lstar` | structure field | NOT A LEAN CLAIM | - | not a theorem |
| 65 | 153-154 | S2b residual: C^2 on all of space (C^1 weak), bounded region, existence not addressed | as entry 5 | as entry 5 | FAITHFUL (H) | the spherical theorems also ask g = phi' > 0 (not listed; minor) | - |
| 66 | 155-161 | S10c-disc residual: first solve proved on all of space, second closed weakly, A6 assembly; remaining AQUAL existence, non-compact densities, uniqueness beyond boxes | entries 82-88 | - | FAITHFUL (H) | - | - |
| 67 | 162-165 | S12d residual | as entry 55 | - | FAITHFUL (H) | - | - |
| 68 | 166-167 | S13d residual | as entry 59 | - | FAITHFUL (H) | - | - |
| 69 | 168-170 | S14b residual | as entry 61 | - | FAITHFUL (H) | - | - |
| 70 | 174-175 | "In spherical symmetry the radial action is stationary on an interval exactly when the field equation holds there" | `ELV1.radial_stationary_iff` (ELV1/Radial.lean:145) | a < b, phi C^2 on [a, b] with phi' > 0 there, rho continuous: Stationary iff d/dr[r^2 mu g] = 4 pi G r^2 rho on [a, b] | FAITHFUL (M) | the hypothesis phi' > 0 on the interval is not stated in the sentence (no field null in the spherical statement) | WITNESSED (C 33) |
| 71 | 175-177 | proof by differentiation under the integral, integration by parts and the fundamental lemma (proved with bumps) | `ELV1.first_variation`, `first_variation_EL`, `fundamental_lemma` (ELV1/Variation.lean) | as named | FAITHFUL (H) | - | WITNESSED |
| 72 | 177-179 | 3-D on bounded open U, phi C^2, rho continuous on closure U: stationary iff field equation at every point of U | `ELV1.D3.formB_stationaryU_iff` | as entry 5 | FAITHFUL (H) | - | WITNESSED |
| 73 | 179-181 | nulls included (flux C^1, derivative 0 at v = 0); general bounded domains included | `ELV1.D3.Jv_contDiff` (ELV1/Nulls3.lean:122), `formB_stationaryU_iff` | a0 > 0 | FAITHFUL (H) | - | PARAMETERS ONLY / WITNESSED |
| 74 | 181 | "a twice-differentiable solution has no field null inside matter" | `ELV1.D3.null_forces_vacuumU` (Domain3.lean:311) | C^2 stationary phi with gsq phi x = 0 at x in U => rho x = 0 | FAITHFUL (H) | - | WITNESSED |
| 75 | 182-183 | uniform core: g ~ sqrt(r), phi ~ r^(3/2), only once differentiable | worked by hand (ELV1 RESULT_A2 says so) | - | NOT A LEAN CLAIM | - | - |
| 76 | 183 | for such potentials the weak form holds and is equivalent to stationarity | `ELV1.D3.formB_weakU_iff` | phi C^1: StationaryU iff the weak form for every C^1 compactly supported test | FAITHFUL (M) | the equivalence is proved; that the cored potential satisfies it is not a Lean statement (the sentence can be read either way) | WITNESSED |
| 77 | 183-185 | "The Bianchi step is PROVED (flat FRW): the contracted Bianchi identity is computed from the FRW metric, so a pure cosmological constant keeps rho_Lambda and a0 constant, while any other equation of state lets both vary" | `ELV1.FRW.bianchi_frw`, `conservation_of_einstein`, `lambda_const_of_einstein`, `a0_const_of_einstein`; `rho_varies` (FRW.lean:199), `a0_varies` (:218) | as entry 45; converse: a > 0, w != -1, conserved, a'(t0) != 0, rho(t0) != 0 => rho not constant | STRONGER IN PROSE (M) | as entry 45: the "so" goes through Einstein's equation on all real t, whose class excludes every flat FRW universe with dust and rho_L >= 0; not stated. The Bianchi identity itself (`bianchi_frw`) and the converse (`rho_varies`) have no such restriction | as entry 45 |
| 78 | 187-188 | flux strictly monotone, from Cauchy-Schwarz and strict increase of t^2/(a0 + t) | `ELV2.JB_strictMono` (ELV2/Monotone.lean:84) | a0 > 0 | FAITHFUL (H) | - | PARAMETERS ONLY |
| 79 | 188-190 | at most one solution on a box, weak or strong; so do the two linear Poisson steps of QUMOND; two stationary points with equal boundary values coincide | `ELV2.weak_unique` (Unique.lean:91), `formB_weak_unique`, `formB_strong_unique`, `poisson_unique` (:288), `stationary_unique` (ELV2/Wire.lean:61) | C^1 solutions, Dirichlet test class, equal boundary values => equal on the closed box | FAITHFUL (M) | the named `stationary_unique` asks abs grad phi > 0 on the closed box (no null) for both; the null-inclusive version follows by composing `formB_stationaryU_iff` with `formB_strong_unique` but is not one declaration. For QUMOND's second step the classical class can be empty (line 204), which leaves "at most one" true | WITNESSED |
| 80 | 190-191 | word PROVED (boxes, Dirichlet data); residuals; existence and Helmholtz NOT FORMALIZED | ELV2 RESULT | - | FAITHFUL (H) | - | - |
| 81 | 192-195 | action density falls as 1/r, integral diverges logarithmically | ELV2 check after the words (not Lean) | - | NOT A LEAN CLAIM | - | - |
| 82 | 197-200 | first QUMOND solve: rho C^2 with compact support; u C^2, lap u = 4 pi G rho everywhere, -> 0 at infinity, the unique decaying solution | `Newton.newtonPot_contDiff` (:64), `newton_poisson` (:631), `newtonPot_decay` (:648), `poisson_unique_decaying` (:717) | as stated; uniqueness among C^2 decaying solutions | FAITHFUL (H) | "unique decaying solution" is among C^2 solutions (context says C^2) | WITNESSED |
| 83 | 200-201 | 46 theorems on Mathlib's convolution calculus, polar integration, IBP, a regularised kernel | DRV1/Newton.lean | - | FAITHFUL (L) | count not recounted | - |
| 84 | 201-202 | phantom source V = nu(abs g_N/a0) g_N proved continuous with explicit bounds | `Newton.phantomV_continuous` (:763), `phantomV_bound` (:749), `phantomV_far` (:786) | a0 > 0: g -> V(g) continuous on R^3; abs V <= abs g + sqrt(a0 abs g); O(1/r) | FAITHFUL (H) | continuity in x needs g_N continuous (A6 `Assemble.gN_continuous`) | PARAMETERS ONLY |
| 85 | 203 | fourth addendum: exact monopole and a remainder decaying like abs(x)^-3 | `Split.monopole_gradient` (DRV1/Split.lean:146), `gN_multipole` (:352), `phantom_remainder_decay` (:411) | rho continuous, support in a ball, centre of mass 0, positive mass | FAITHFUL (M) | centre of mass 0 not stated (no loss: translation) | WITNESSED |
| 86 | 203-205 | fifth: "a classical twice-differentiable second solve does NOT exist: at a null of the Newtonian field the phantom source grows like the square root of the distance" | `Solve2.null_no_go` (DRV1/Solve2.lean:30) | a0, c > 0; Phi : E3 -> R with grad Phi(x) = -V(-c x) at EVERY x != 0 => Phi not C^2 at 0 | STRONGER IN PROSE (M) | the Lean covers one model: g_N exactly -c x at every point (an isotropic linear field on all of space) and a potential whose gradient equals -V (the curl-free reading). The sentence says "at a null" of any Newtonian field and "a classical second solve" (lap Phi = div V) in general. The docstring itself says "near the isotropic linear null" | WITNESSED (no-go about an existing potential) |
| 87 | 205-206 | read weakly, the second solve is CLOSED for every continuous remainder of that decay | `Solve2.phiW_integrable` (:293), `Solve2.phiW_weak` (:471) | W continuous, abs W <= C/(1 + abs y)^3; psi C^3 compact support: int Phi_W lap psi = -int W . grad psi | FAITHFUL (H) | - | WITNESSED |
| 88 | 206-208 | sixth: uniform-ball monopole; QUMOND's second solve CLOSED weakly for QUMOND's own field; residual AQUAL existence and non-compact densities | `Assemble.qumond_weak_solve` (DRV1/Assemble.lean:302) | rho continuous, support in closedBall 0 R, centre of mass 0, G int rho > 0; psi C^3 compact support: int (Phi_W - Phi_s) lap psi = -int grad psi . V(g_N) | FAITHFUL (H) | - | WITNESSED |
| 89 | 211-213 | action (A); no c1, c2, c3 term | QX17 / PNX1 | - | NOT A LEAN CLAIM | - | - |
| 90 | 213-218 | PNX1 sympy variation; screened equations Einstein's; unique static solution; alpha1 = alpha2 = 0 | sympy | - | NOT A LEAN CLAIM | said to be computer algebra | - |
| 91 | 218-219 | "A Lean library checks the extracted coefficient equations." | `PNX1.static_ppn_unique` (PNX1/Extract.lean:29), `zetas_zero` (:53), `xx_consistent` (:64), `derived_zero_at_c14_zero` (:88) | linear equations typed from sympy output; iff gamma = beta = 1, xi = 0, ... | FAITHFUL (H) | - | NO HYPOTHESES / PARAMETERS ONLY |
| 92 | 222-228 | alpha2 words; the two formulas differ by c14^2 (c14 + 3 c2)/(2 c2 (2 - c14)); both 0/0 at the action | `PNX1.khronon_vs_km3` (:76), `fj_undefined_at_action` (:83) | c2 != 0, c14 != 2: algebraic difference; denominators vanish at zero constants | FAITHFUL (H) | gate words outside this lane | PARAMETERS ONLY / NO HYPOTHESES |
| 93 | 230-235 | regimes U, S-hold, Helmholtz term, mutation with lambda | PNX1 sympy | - | NOT A LEAN CLAIM | - | - |
| 94 | 238-241 | AQUAL and the algebraic rule agree exactly in spherical, slab and cylinder symmetry; Helmholtz identification NOT FORMALIZED | `Field.spherical_law`, `Disc.slab_exact`, `Disc.cylinder_exact` | spherical: AQUAL => law. slab, cylinder: from the one-dimensional relation g' = (nu g_N)' (resp. (R g)' = (R nu g_N)') | FAITHFUL (L) | the slab and cylinder theorems start from the reduced relation, not from the AQUAL equation in that symmetry; the AQUAL step (mu g)' = g_N' then inversion is elementary and the spherical analogue is proved, so no gap that matters | WITNESSED |
| 95 | 257 | the curl term is a numerical bound, not a Lean theorem | - | - | NOT A LEAN CLAIM | - | - |
| 96 | 262-264 | kappa enters only the value theorems; law, Tully-Fisher, phantom, lensing, Solar-System and background theorems hold for any kappa | `Law.*`, `Phantom.*`, `Lensing.*`, `Solar.*`, `Cosmo.*` take a0 as a parameter; `Scale.btfr_tied` any kappa > 0 | - | FAITHFUL (M) | - | - |
| 97 | 286-288 | P14 and P16 "stated exactly as a Lean structure with its consequences proved"; rule 6 not constructible in the action family | `P14Screen.*`, `P16Joint.*` (DRV1/Rules.lean) | structures with consequences | FAITHFUL (M) | NVA1: `P16Joint.lensing_inside` is algebra under `if True`. "Not constructible" is FORM6's result, not a Lean theorem, and is not claimed as Lean here | WITNESSED |
| 98 | 303-304 | "The proofs are machine-checked" | all | - | FAITHFUL (H) | - | - |
| 99 | 305-306 | a Lean theorem certifies a formula from its premises, not nature | - | limit | NOT A LEAN CLAIM | - | - |
| 100 | 309-310 | covariant variation and PN extraction are computer algebra, not Lean | - | limit | NOT A LEAN CLAIM | - | - |

## Counts

| verdict | entries |
|---|---|
| FAITHFUL | 69 |
| STRONGER IN PROSE | 11 |
| WEAKER IN PROSE | 0 |
| NOT A LEAN CLAIM | 20 |
| NOT DECIDED | 0 |
| total | 100 |

STRONGER IN PROSE: entries 15, 21, 44, 45, 56, 57, 58, 60, 62, 77, 86. Entries 21 and 44 are one claim (text and table
row), as are 45 and 77 (table row and section 4), so 9 distinct gaps. Beyond the two controls (56, 58): 9 entries,
7 distinct gaps.

## STRONGER IN PROSE entries, with a proposed corrected sentence

| # | line | proposed sentence (one line) | confidence |
|---|---|---|---|
| 15 | 57-61 | "Everything downstream of it is a theorem: mu, the field equation, the law and nu; the tie a0 = kappa c sqrt(G rho_DE) is postulated (monomial form P5, kappa P6, footing P7), and units then fix its exponents." | M |
| 21 | 73 | "kappa is a0/(c sqrt(G rho)); the theorems hold for every kappa and none fixes its value (a reading of the record, not a Lean theorem)." | L |
| 44 | 127 | S8e: "kappa = a0/(c sqrt(G rho)) (an identity); no theorem fixes its value" | L |
| 45 | 128 | S9: "a0 constant in time: PROVED if Lambda is conserved on its own (flat FRW, a > 0 at all times); the Bianchi route is proved only for backgrounds positive at all times, which excludes a big bang" | M |
| 56 | 139 | S13a: "a conserved current dilutes as cold dust (the background structure has no member with matter and rho_L >= 0)" | L-M |
| 57 | 140 | S13b: "algebra of the clock sector's background energy and stress, as given by QX17B (not derived from the clock action)" | L |
| 58 | 141 | S13c: "expansion rate with the cold share, as an identity at each instant; no member of the background structure has matter and rho_L >= 0" | M |
| 60 | 143 | S14a: "static-law health: no ghost, ellipticity, and (y nu)' > 1 (the scalar condition behind QUMOND's inversion)" | L-M |
| 62 | 145 | S15: "counted once (rule 5, a postulate): total mass is one plus the share times the baryons, as arithmetic" | L-M |
| 77 | 183-185 | "The contracted Bianchi identity is computed on flat FRW; a Lambda conserved on its own keeps rho_Lambda and a0 constant; derived from Einstein's equation, this holds only for backgrounds positive at all times, which no universe with dust and rho_L >= 0 is." | M |
| 86 | 203-205 | "The fifth shows that at an isotropic linear null (g_N = -c x) no potential C^2 at the null has gradient -V(g_N): the phantom source grows like the square root of the distance." | M |

## Controls

- S13a (entry 56): STRONGER IN PROSE, as the criteria expect, but with low-to-medium confidence. The row's words are
  carried without restriction by `Cosmo.conserved_comoving` (no Friedmann hypothesis; a = e^t, n = e^(-3t) is a
  member). The verdict rests on the spine's top theorem for the step, `Background.dust`, whose class has no member with
  baryons and rho_L >= 0. The lead should decide which reading the row's PROVED stands on.
- S13c (entry 58): STRONGER IN PROSE, medium confidence. The expansion history needs the background structure
  (`Background.expansion`), which has no member with matter and rho_L >= 0; `friedmann_share` is a one-instant rewrite
  of the postulated Friedmann equation.
- Search of the whole note for a statement of the restriction: none. The only related text is line 86 ("de Sitter"
  named as the background instance), which says what the witness is, not that no member with matter exists. The
  words "matter", "big bang" and "rho_L >= 0" do not occur with the background anywhere; the Limits section does not
  mention it. DRV1 DEPARTURES D7 states it in prose, but the note does not carry D7.

## Headline assessment (title and abstract, as printed today, record at origin)

- The specific mathematical claims of the abstract are true as printed, through these theorems:
  the law derived from the action in spherical symmetry (`ELV1.law_of_stationary`, `ELV1.staticSphereOfStationary`,
  `DRV1.Field.spherical_law`); the 3-D field equation as the Euler-Lagrange equation on any bounded open region, nulls
  included (`ELV1.D3.formB_stationaryU_iff`, `ELV1.D3.formB_weakU_iff`, `ELV1.D3.Jv_contDiff`); at most one solution
  on boxes with Dirichlet data (`ELV2.formB_weak_unique`, `ELV2.formB_strong_unique`); the first QUMOND solve on all
  of space (`DRV1.Newton.newton_poisson`, `DRV1.Newton.poisson_unique_decaying`). The post-Newtonian sentence is
  computer algebra and says so. No cited theorem behind these is DEGENERATE or restricted in NVA1's tables.
- Two abstract sentences are not true as printed in full: "26 steps are PROVED" includes S13a and S13c (and S9 by its
  Bianchi route), whose structure-level theorems hold on classes with no universe containing matter and rho_L >= 0;
  and "Every open gap is named" is false, because that restriction is not named anywhere in the note.
- The title's "What Is Proved, What Is Postulated" is accurate for the law, the field equation and the scale; it
  is not accurate for S15 (a postulate shown as PROVED) and the background rows.

## Limits

- Compares sentences with Lean statements; proves nothing new; judges no physics. Numbers, data and gate words are
  outside.
- The S9 restriction (entries 45, 77) is my reasoning from the Lean hypotheses and NVA1's proof for `Background`; it is
  not a Lean proof. The axiom counts (entry 28) and theorem counts (entry 83) were not re-run.
- No note, kit or Lean file was edited.
