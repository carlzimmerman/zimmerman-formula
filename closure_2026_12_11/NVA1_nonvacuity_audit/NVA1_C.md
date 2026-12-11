# NVA1 part C — non-vacuity audit of ELV1, ELV1.D3, ELV1.FRW, ELV2 and SOB1 names cited by the spine

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` (frozen words). Input: the 51 names of `## part C` in `NVA1_INPUT_LIST.txt`.
Lean: `NVA1_C.lean` (umbrella, namespace `NVA1.C`), `NVA1_C1.lean`, `NVA1_C2.lean`, `NVA1_C3.lean`,
`NVA1_C_Moraw.lean`; twin `twins/NVA1_C_T.lean`. Record paths below are relative to `fable_independent_2026/lean_2026/`.
A witness written `w_X : True` applies the record theorem `X` to explicit arguments inside its proof (`have h := X …`):
it compiles only if every hypothesis is met at once by those arguments.

## Table

| # | name in list | declaration (file:line) | kind | hypotheses (short) | verdict | Lean witness / proof | note |
|---|---|---|---|---|---|---|---|
| 1 | ELV1.D3.Jv_contDiff | ELV1/Nulls3.lean:122 | theorem | 0 < a0 | PARAMETERS ONLY | `w_Jv_contDiff` (NVA1_C2.lean:185), a0 = 1 | conclusion C^1 |
| 2 | ELV1.D3.MorawetzIntegration | ELV1/Morawetz4.lean:267 | def : Prop | quantifies over psi: C^2 on R^4, A psi_tt = B Lap psi, psi(t, y) = 0 for y outside ONE compact Ks for ALL t in R | DEGENERATE | `degenerate_MorawetzIntegration_class` (NVA1_C_Moraw.lean:75): for A, B > 0 every such psi is 0; `degenerate_MorawetzIntegration_any_C` (:222): the bound holds with every C; `degenerate_MorawetzIntegration_negC` (:238): with C = -1; `degenerate_MorawetzIntegration_trivial` (:247): the Prop with C = 0; `MorawetzIntegration_class_has_zero` (:252): psi = 0 is in the class (not EMPTY) | Proof uses the record's own lemmas: smoothed bulk (eps = 1) >= c0 (A psi_t^2 + B grad^2) on R x Ks (`bulkF_lower`, the algebra of `bulkF_nonneg`), so 2 c0 E(0) T <= int_0^T int bulk = F(0) - F(T) <= 2 max(2, 5A/B) E(0) for all T (`ftc_eps`, `F_bound`, `km1_energy_conserved`), hence E = 0 and psi = 0. A support compact uniformly in all of t excludes every non-zero wave (Huygens). Spine S14b row is OPEN at the list's origin: no ROW TEXT TO CHECK. See "Record items" below on `morawetzIntegration_proved` and ELV1 spine patch 5 |
| 3 | ELV1.D3.energy_identity | ELV1/Wave4.lean:115 | theorem | ContDiffAt 2 psi at x; K, G differentiable at x; d_t K = d_t G = 0 at x; G symmetric | WITNESSED | `w_energy_identity` (NVA1_C2.lean:197): K = 1, G = delta, psi = x_0 x_1, x = 0 | pointwise identity |
| 4 | ELV1.D3.first_variation3 | ELV1/Variation3.lean:98 | theorem | L has derivative L', L' continuous, rho continuous on box, phi C^1, eta C^1 | WITNESSED | `w_first_variation3` (NVA1_C2.lean:114): L = s, rho = 1, phi = (x_0 - 1/2)^2, eta = bump | eta non-zero (`nontrivial_IsTest3`) |
| 5 | ELV1.D3.flux_eq | ELV1/FormB3.lean:144 | theorem | 0 < G, 0 < a0, 0 < gsq phi x | WITNESSED | `w_flux_eq` (NVA1_C2.lean:125): phi = x_0 (gsq = 1), x = box centre | |
| 6 | ELV1.D3.formB_stationary3_iff | ELV1/FormB3.lean:184 | theorem | 0 < G, a0; a <= b; phi C^2; rho continuous on box; gsq phi > 0 on the closed box | WITNESSED | `w_formB_stationary3_iff` (NVA1_C2.lean:129): phi = x_0; and `stat_phiX` (:272) proves Stationary3 for phi = x_0, rho = 0 | class `IsTest3` non-trivial (`nontrivial_IsTest3`, :62) |
| 7 | ELV1.D3.formB_stationary3_iff_all | ELV1/Nulls3.lean:203 | theorem | 0 < G, a0; a <= b; phi C^2; rho continuous | WITNESSED | `w_formB_stationary3_iff_all` (NVA1_C2.lean:134): phi = (x_0 - 1/2)^2 (has a null plane) | |
| 8 | ELV1.D3.formB_stationaryU_iff | ELV1/Domain3.lean:268 | theorem | 0 < G, a0; U open, bounded; phi C^2; rho continuous on U | WITNESSED | `w_formB_stationaryU_iff` (NVA1_C2.lean:150): U = open unit cube, phi = (x_0 - 1/2)^2 | class `IsTestU` non-trivial (`nontrivial_IsTestU`, :66); every C^2 field is stationary for its own source (`stationary_of_source`, :169) |
| 9 | ELV1.D3.formB_weakU_iff | ELV1/Domain3.lean:288 | theorem | 0 < G, a0; U open, bounded; phi C^1; rho continuous on U | WITNESSED | `w_formB_weakU_iff` (NVA1_C2.lean:155) | |
| 10 | ELV1.D3.fundamental_lemma3 | ELV1/Variation3.lean:224 | theorem | f continuous on box; int eta f = 0 for every eta in IsTest3 | WITNESSED | `w_fundamental_lemma3` (NVA1_C2.lean:122): f = 0 | by design the hypothesis forces f = 0 (that is the conclusion); the class quantified over is non-trivial (`nontrivial_IsTest3`) |
| 11 | ELV1.D3.null_forces_vacuumU | ELV1/Domain3.lean:311 | theorem | 0 < G, a0; U open bounded; phi C^2; rho continuous; StationaryU; x in U; gsq phi x = 0 | WITNESSED | `w_null_forces_vacuumU` (NVA1_C2.lean:181): phi = (x_0 - 1/2)^2, rho = div J(grad phi) (`stationary_of_source`), x = cube centre (a null) | rho = 0 at the null is the conclusion; phi non-constant (`psiQ_nonconst`) |
| 12 | ELV1.D3.spherical_consistency | ELV1/Spherical3.lean:120 | theorem | Phi' = g on (0, inf); g > 0; 0 < Nrm x; HasDerivAt q dq | WITNESSED | `w_spherical_consistency` (NVA1_C2.lean:188): Phi(s) = s, g = 1, x = (1, 1, 1) | |
| 13 | ELV1.D3.stationaryU_iff | ELV1/Domain3.lean:229 | theorem | U open bounded; L' derivative of L, continuous; rho continuous on U; phi C^1; flux C^1 on an open V containing U | WITNESSED | `w_stationaryU_iff` (NVA1_C2.lean:144): L = s, V = R^3, phi = (x_0 - 1/2)^2 | |
| 14 | ELV1.EL_of_stationary | ELV1/Radial.lean:188 | theorem | 0 < G, a0; phi, phi' derivatives on (0, inf); phi'' continuous; phi' > 0; rho continuous; Stationary on every [a, b] in (0, inf) | WITNESSED | `w_EL_of_stationary` (NVA1_C1.lean:134): phi = r, rho = 2/(4 pi G (a0+1) r); `unit_field_stationary_all` (:102) proves Stationary on every [a, b] | class `IsTest` non-trivial (`nontrivial_IsTest`, :36) |
| 15 | ELV1.FRW.a0_const_of_einstein | ELV1/Bianchi.lean:193 | theorem | a > 0, a', a'' derivatives; rho_L, rho_m derivatives; k != 0; Einstein with T = Lambda (p = -rho_L) + rest; rest conserved | WITNESSED | `w_a0_const_of_einstein` (NVA1_C1.lean:286): a = cosh t, rho_L = 1, rest rho = 3 tanh^2 - 1 (non-constant, `rest_not_const`) | rho_L constant is the conclusion |
| 16 | ELV1.FRW.a0_varies | ELV1/FRW.lean:218 | theorem | a > 0, derivatives; w != -1; conserved; rho(t0) != 0; a'(t0) != 0; rho > 0; kappa, c, G > 0 | WITNESSED | `w_a0_varies` (NVA1_C1.lean:227): a = e^t, w = 0, rho = e^{-3t} | |
| 17 | ELV1.FRW.bianchi_frw | ELV1/Bianchi.lean:152 | theorem | a > 0; a', a'' derivatives | WITNESSED | `w_bianchi_frw` (NVA1_C1.lean:193): a = e^t | |
| 18 | ELV1.FRW.christoffel | ELV1/FRW.lean:101 | theorem | a > 0; a' derivative | WITNESSED | `w_christoffel` (NVA1_C1.lean:184): a = e^t | |
| 19 | ELV1.FRW.conservation_iff | ELV1/FRW.lean:169 | theorem | a > 0; a', rho' derivatives | WITNESSED | `w_conservation_iff` (NVA1_C1.lean:200): a = e^t, rho = e^{-3t}, p = 0; `cons_dust` (:206) uses the iff | |
| 20 | ELV1.FRW.conservation_of_einstein | ELV1/Bianchi.lean:163 | theorem | a > 0; a', a'' derivatives; k != 0; G^{mu nu} = k T^{mu nu} | WITNESSED | `w_conservation_of_einstein` (NVA1_C1.lean:246): a = cosh t, rho = 3 tanh^2 t (non-constant, `rhoC_not_const`), p from Einstein (`einstein_cosh`, :240) | |
| 21 | ELV1.FRW.einstein | ELV1/Bianchi.lean:97 | theorem | a > 0; a', a'' derivatives | WITNESSED | `w_einstein` (NVA1_C1.lean:190): a = e^t | |
| 22 | ELV1.FRW.lambda_a0_const | ELV1/FRW.lean:193 | theorem | a > 0; derivatives; conserved with p = -rho | WITNESSED | `w_lambda_a0_const` (NVA1_C1.lean:219): a = e^t, rho = 1 | rho constant by design (the theorem's conclusion) |
| 23 | ELV1.FRW.lambda_const_of_einstein | ELV1/Bianchi.lean:175 | theorem | as row 15 without kappa, c, G | WITNESSED | `w_lambda_const_of_einstein` (NVA1_C1.lean:280): a = cosh t | as row 15 |
| 24 | ELV1.FRW.lambda_rho_const | ELV1/FRW.lean:182 | theorem | a > 0; derivatives; conserved with p = -rho | WITNESSED | `w_lambda_rho_const` (NVA1_C1.lean:216): a = e^t, rho = 1 | rho constant by design |
| 25 | ELV1.FRW.rho_varies | ELV1/FRW.lean:199 | theorem | a > 0; derivatives; w != -1; conserved; rho(t0) != 0; a'(t0) != 0 | WITNESSED | `w_rho_varies` (NVA1_C1.lean:222): a = e^t, w = 0, rho = e^{-3t} | |
| 26 | ELV1.FRW.ricci | ELV1/Bianchi.lean:77 | theorem | a > 0; a', a'' derivatives | WITNESSED | `w_ricci` (NVA1_C1.lean:187): a = e^t | |
| 27 | ELV1.FRW.x | none (not a declaration) | naming placeholder | — | NOT DECIDED | — | SPINE.md line 76 writes "`ELV1.FRW.x`" as a pattern for the ELV1.FRW names; no Lean declaration has this name, so there is nothing to audit. Tried: search of ELV1/*.lean. Missing: nothing; every ELV1.FRW name the spine cites is a row of this table (15-26) |
| 28 | ELV1.Lrad_hasDeriv | ELV1/Radial.lean:80 | theorem | 0 < G, 0 < a0 | PARAMETERS ONLY | `w_Lrad_hasDeriv` (NVA1_C1.lean:88): G = a0 = 1, p = 2 | |
| 29 | ELV1.first_variation | ELV1/Variation.lean:61 | theorem | L' derivative of L, continuous; k, j continuous on [a, b]; phi C^1 data; eta, eta1 derivative, continuous | WITNESSED | `w_first_variation` (NVA1_C1.lean:43): k = 1, j = r, L = p^2, phi = r^2, eta = r(1 - r) | eta non-zero |
| 30 | ELV1.first_variation_EL | ELV1/Variation.lean:124 | theorem | as row 29 plus (k L'(phi'))' = J' continuous, eta(a) = eta(b) = 0 | WITNESSED | `w_first_variation_EL` (NVA1_C1.lean:50): J' = 4 | |
| 31 | ELV1.fundamental_lemma | ELV1/Variation.lean:217 | theorem | a < b; E continuous; int eta E = 0 for every IsTest eta | WITNESSED | `w_fundamental_lemma` (NVA1_C1.lean:78): E = 0; `w_bump_separates` (:83) | by design E = 0 (conclusion); the class `IsTest` is non-trivial (`nontrivial_IsTest`) and separates (record `bump_test_pos`) |
| 32 | ELV1.law_of_stationary | ELV1/Radial.lean:204 | theorem | row 14's hypotheses plus g_N = G M / r^2, M' = 4 pi r^2 rho, r^2 (mu g - g_N) -> 0 at 0+ | WITNESSED | `w_law_of_stationary` (NVA1_C1.lean:156): phi = r, g = 1, g_N = 1/2, M = r^2/2 (G = a0 = 1) | non-constant phi; rho > 0 |
| 33 | ELV1.radial_stationary_iff | ELV1/Radial.lean:145 | theorem | 0 < G, a0; a < b; phi, phi' derivatives; phi'' continuous; phi' > 0 on [a, b]; rho continuous | WITNESSED | `w_radial_stationary_iff` (NVA1_C1.lean:92): [1, 2], phi = r^2, rho = 1 | |
| 34 | ELV1.staticSphereOfStationary | ELV1/Radial.lean:217 | noncomputable def | row 32's hypotheses plus M > 0, rho >= 0 on (0, inf) | WITNESSED | `w_staticSphereOfStationary` (NVA1_C1.lean:165), with M(2) = 2 (`w_staticSphere_nontrivial`, :173) | builds a `DRV1.StaticSphere` |
| 35 | ELV1.stationary_iff_EL | ELV1/Variation.lean:241 | theorem | a < b; row 30's data | WITNESSED | `w_stationary_iff_EL` (NVA1_C1.lean:63) | |
| 36 | ELV1.x | none (not a declaration) | naming placeholder | — | NOT DECIDED | — | SPINE.md line 76 placeholder "`ELV1.x`" for the ELV1 names; no declaration. Every ELV1 name the spine cites is a row here (14, 28-35) |
| 37 | ELV2.JB_strictMono | ELV2/Monotone.lean:84 | theorem | 0 < a0 | PARAMETERS ONLY | `w_JB_strictMono` (NVA1_C2.lean:210), a0 = 1 | |
| 38 | ELV2.formB_strong_unique | ELV2/Unique.lean:276 | theorem | 0 < a0; a <= b; phi1, phi2 C^1; fluxes C^1; div flux = 4 pi G rho on the open box (both); phi1 = phi2 on the boundary | WITNESSED | `w_formB_strong_unique` (NVA1_C2.lean:245): phi1 = phi2 = x_0, rho = 0 | one non-constant solution taken twice meets the hypotheses on two solutions; `w_no_bc` (:287, record `no_bc_not_unique`) shows the boundary hypothesis is not idle |
| 39 | ELV2.formB_weak_unique | ELV2/Unique.lean:265 | theorem | 0 < a0; a <= b; phi1, phi2 C^1; IsWeakSol both; boundary agreement | WITNESSED | `w_formB_weak_unique` (NVA1_C2.lean:240): phi = x_0 | test class `IsDirTest` non-trivial (`nontrivial_IsDirTest`, :70) |
| 40 | ELV2.poisson_unique | ELV2/Unique.lean:288 | theorem | a <= b; phi1, phi2 C^1; grad C^1; div grad = sigma (both); boundary agreement | WITNESSED | `w_poisson_unique` (NVA1_C2.lean:253): phi = x_0, sigma = 0 | as row 38 |
| 41 | ELV2.stationary_unique | ELV2/Wire.lean:61 | theorem | 0 < G, a0; a <= b; phi1, phi2 C^2; rho continuous; gsq > 0 on the closed box (both); Stationary3 (both); boundary agreement | WITNESSED | `w_stationary_unique` (NVA1_C2.lean:280): phi = x_0, rho = 0 (`stat_phiX`) | as row 38 |
| 42 | ELV2.strong_is_weak_on | ELV2/Unique.lean:172 | theorem | a <= b; W open, closed box inside W; flux C^1 on W; strong equation on the open box | WITNESSED | `w_strong_is_weak_on` (NVA1_C2.lean:232): W = R^3, J = JB 1, phi = x_0 | |
| 43 | ELV2.weak_unique | ELV2/Unique.lean:91 | theorem | a <= b; J strictly monotone, continuous; phi1, phi2 C^1; IsWeakSol both; boundary agreement | WITNESSED | `w_weak_unique` (NVA1_C2.lean:235): J = JB 1, phi = x_0 | as row 38 |
| 44 | SOB1.Box.LiebermanC1 | SOB1/Lieberman.lean:68 | def : Prop | for every a, rho with rho essentially bounded and the weak EL, every open O with closure in Q: a C^1 representative on O | CONDITIONAL ON AN OPEN ITEM | `w_LiebermanC1_premises` (NVA1_C3.lean:149): the premises of the Prop are met at once by non-zero data (rho = phi_0, bounded, `phi0_bdd`; a = the box minimiser; O = ball of radius 1/8 at the cube centre) | The Prop is Lieberman (1991) Thm 1.7, cited, nowhere proved; the record says so in Lieberman.lean:66 ("stated as a proposition (NOT assumed as an axiom)") and SPINE.md S2b row ("MODULO Lieberman 1991 Thm 1.7, carried as the Prop") and checklist item 8 (c). The S2b row's word is OPEN and states the condition: no ROW TEXT TO CHECK |
| 45 | SOB1.Box.aqual_existsUnique | SOB1/Functional.lean:225 | theorem | B : Box (sides > 0), K : Coef (c, a0 > 0), g, rho | PARAMETERS ONLY | `w_aqual_existsUnique` (NVA1_C3.lean:54): unit cube, form B's coefficients at G = a0 = 1, g = 0, rho = U(e_0) | the minimiser for this rho is non-zero (`minimiser_ne_zero`, :64) |
| 46 | SOB1.Box.bw_bounded | SOB1/Forms.lean:31 | theorem | B : Box; a in H^1_0 | PARAMETERS ONLY | `w_bw_bounded` (NVA1_C3.lean:52): a = e_0 (U e_0 != 0, `U_e0v_ne`, :33) | |
| 47 | SOB1.Box.formB_strong_EL_ae_data | SOB1/NirFlux.lean:347 | theorem | 0 < G, a0; F : CutFam B; rho = U r a.e.; a a minimiser | WITNESSED | `w_formB_strong_EL_ae_data` (NVA1_C3.lean:128): F = `F1` (:109, a model of `CutFam` built here), r = e_0, rho = U e_0, a = the minimiser, a != 0 | the record has no model of `CutFam`; `F1` supplies one (eta = 1 at the centre, `F1_nontrivial`, :124) |
| 48 | SOB1.EX.box_step | SOB1/Exhaust.lean:25 | theorem | B : Box, K : Coef, g, rho | PARAMETERS ONLY | `w_box_step` (NVA1_C3.lean:57) | |
| 49 | SOB1.R3U.unique_R3 | SOB1/Unique.lean:78 | theorem | A continuous, monotone, strictly monotone; WeakSol A rho u1, u2; u1 - u2 -> 0 at infinity; decay bound for R0 <= abs x | WITNESSED | `w_unique_R3` (NVA1_C3.lean:220): A = Riesz map (linear flux, `Ariesz_mono`, `Ariesz_strict`), u1 = u2 = x_0 (non-constant, `ux_nonconst`), rho = 0, K = 0 | WeakSol for x_0 proved (`weak_ux`, :212, integration by parts) |
| 50 | SOB1.RN.radial_identity | SOB1/Renorm.lean:34 | theorem | none (h : R -> R, a, b in an inner-product space) | NO HYPOTHESES | instance `w_radial_identity` (NVA1_C3.lean:229), E = R, h = id | |
| 51 | SOB1.Torus.g8b_chain_T3 | SOB1/Torus.lean:375 | theorem | 0 < l; 0 < delta; 0 < K; delta <= 1/K; delta abs(v)^2 <= v^T H v <= abs(v)^2/K; c0 1 <= G (operator order) | WITNESSED | `w_g8b_chain_T3` (NVA1_C3.lean:251): l = 1, H = identity, delta = K = c0 = 1, G = identity | |

## Counts

| verdict | count |
|---|---|
| NO HYPOTHESES | 1 |
| PARAMETERS ONLY | 6 |
| WITNESSED | 40 |
| DEGENERATE | 1 |
| EMPTY | 0 |
| CONDITIONAL ON AN OPEN ITEM | 1 |
| NOT DECIDED | 2 |
| total | 51 |

DEGENERATE outside `BHS1/Stationary.lean`: 1 (`ELV1.D3.MorawetzIntegration`). ROW TEXT TO CHECK flags: 0.
NOT DECIDED: 2 of 51 (3.9 %), both naming placeholders, not declarations.

## SC2: Prop-valued structures and `def … : Prop` used as hypotheses

- `ELV1.IsTest` (ELV1/Variation.lean): modelled, non-zero, `nontrivial_IsTest` (NVA1_C1.lean:36); record `bump_test_pos`.
- `ELV1.Stationary` (ELV1/Variation.lean): modelled on every [a, b] in (0, inf), `unit_field_stationary_all`
  (NVA1_C1.lean:102); record `unit_field_stationary` ([1, 2] only).
- `ELV1.D3.IsTest3`, `ELV1.D3.IsTestU`: modelled, non-zero bump, `nontrivial_IsTest3`, `nontrivial_IsTestU`
  (NVA1_C2.lean:62, 66).
- `ELV1.D3.Stationary3`: modelled with phi = x_0, `stat_phiX` (NVA1_C2.lean:272).
- `ELV1.D3.StationaryU`: modelled for every C^2 field with its own source, `stationary_of_source` (NVA1_C2.lean:169).
- `ELV1.D3.MorawetzIntegration` (listed itself): proved in the record by `ELV1.D3.morawetzIntegration_proved`
  (ELV1/Integrate5.lean:267, ELV1 A4) and here by `degenerate_MorawetzIntegration_trivial`; its class is {0}
  (DEGENERATE).
- `ELV2.IsDirTest`: modelled, non-zero, `nontrivial_IsDirTest` (NVA1_C2.lean:70).
- `ELV2.IsWeakSol`: modelled with phi = x_0 (`weakX`, NVA1_C2.lean; record `strong_is_weak`).
- `ELV2.StrictMonoFlux`: proved in the record (`JB_strictMono`, `id_strictMono`).
- `SOB1.Box.CutFam` (structure): NO model in the record; model `F1` (NVA1_C3.lean:109).
- `SOB1.Box.LiebermanC1`: nowhere proved (cited literature theorem); premises met (`w_LiebermanC1_premises`).
- `SOB1.R3U.WeakSol`: modelled with the Riesz flux and u = x_0, `weak_ux` (NVA1_C3.lean:212); the record's own model
  `weakSol_zero` is for A = 0 only.
- `SOB1.Box`, `SOB1.Coef` (structures with positivity fields): models `B1`, `K1` (NVA1_C3.lean); record `formBCoef`.
- Not a hypothesis but a structure built by a listed name: `DRV1.StaticSphere` (instance
  `w_staticSphereOfStationary`).

## SC3: hypotheses that restrict a point to a set, and their non-emptiness

- `flux_eq`: 0 < gsq phi x — met at the cube centre for phi = x_0.
- `formB_stationary3_iff`, `stationary_unique`: gsq phi > 0 on the closed box — met everywhere for phi = x_0.
- `null_forces_vacuumU`: x in U and gsq phi x = 0 — met at the cube centre for phi = (x_0 - 1/2)^2 (`bc_mem`,
  `gsq_psiQ_bc`).
- `spherical_consistency`: 0 < Nrm x — met at (1, 1, 1).
- `radial_stationary_iff`, `first_variation(_EL)`, `stationary_iff_EL`, `fundamental_lemma`: [a, b] with a < b —
  [1, 2] and [0, 1].
- `EL_of_stationary`, `law_of_stationary`, `staticSphereOfStationary`: r in (0, inf) — every r > 0.
- `fundamental_lemma3`, `first_variation3`, box theorems of ELV2: closed box [0, 1]^3, a <= b.
- `formB_stationaryU_iff`, `formB_weakU_iff`, `stationaryU_iff`: U open, bounded — the open unit cube.
- `LiebermanC1`: O open with closure in Q — the ball of radius 1/8 at the cube centre, non-empty.
- `formB_strong_EL_ae_data`: the set {eta > 1/2} of the cut-off — contains the cube centre (eta = 1 there).
- `unique_R3`: R0 <= norm x — R0 = 1.
- `MorawetzIntegration`: x outside a compact Ks for every t — the only member is psi = 0.

## Regularity index and support condition of every function class met (one line each)

- `ELV1.IsTest`: C^1 on R (derivative everywhere, continuous), zero at a and b; no support condition. Finite index.
- `ELV1.D3.IsTest3` / `IsTestU`: C^1, compact support, tsupport inside the open box / U. Finite index.
- `ELV2.IsDirTest`: C^1, zero on the boundary of the closed box. Finite index.
- Fields phi in ELV1.D3 / ELV2: C^2 (stationary forms) or C^1 (weak forms). Finite index.
- `MorawetzIntegration` class: C^2 on R^4, spatial support in one compact set for all t in R (the condition that
  makes the class {0}).
- `energy_identity`: ContDiffAt 2 at one point; media differentiable at that point.
- `SOB1.Box.CutFam`: C^1, compact support, values in [0, 1], bounded gradient, margin 2 h0 inside W.
- `SOB1.Box.TestSp` (in conclusions): C^1, compact support, tsupport in the given set.
- `LiebermanC1` conclusion: ContDiffOn 1 on O.
- `SOB1.R3U.WeakSol`: u C^1 on R^3; test functions C^1 with compact support.
- SOB1 box spaces: H^1_0(Q) (sine-series l^2), L^2(Q).
- `g8b_chain_T3`: operators on l^2 over Z^3 \ {0}; no pointwise regularity.
- No class in part C uses `ContDiff ℝ ⊤` (analytic in the pinned Mathlib) or `ω`; all indices are 1 or 2.

## Record items that looked wrong

- `ELV1.D3.morawetzIntegration_proved` (ELV1/Integrate5.lean:267; addendum A4, after the list's origin) proves
  `MorawetzIntegration A B R` for all A, B, R > 0. The proof is valid, but the Prop is vacuous: its class holds only
  psi = 0 (`degenerate_MorawetzIntegration_class`), and the same bound holds with C = -1. The A4 result text
  ("MORAWETZ PROVED (Minkowski)") and ELV1 spine patch 5 (closure_2026_12_10/ELV1_variation_and_bianchi/
  ELV1_SPINE_PATCH_5.md, written, not applied; it would write "the integrated local energy decay are PROVED" and
  strike the checklist item) therefore claim a decay estimate that says nothing about any non-zero wave. The cause
  is the support hypothesis `∃ Ks compact, ∀ t y, y ∉ Ks → psi (emb t y) = 0` (uniform in all t in R). A
  non-vacuous statement would bound int_0^T for solutions whose support at time t lies in a ball of radius R0 + c t
  (finite propagation speed), or for finite-energy data. The energy theorems (`energy_conserved`,
  `km1_energy_conserved`) use a support that is uniform only locally in t and are not affected.
- `SOB1.Box.CutFam` had no model anywhere in the record; one exists (`F1`), so the theorems that take a `CutFam`
  are not vacuous on that account.

## Compile, axioms, twin

- `NVA1_C1.lean` exit 0; `NVA1_C2.lean` exit 0; `NVA1_C3.lean` exit 0; `NVA1_C_Moraw.lean` exit 0; `NVA1_C.lean`
  exit 0 (scratch compile against the record's build, one file at a time).
- `check_C.lean` (scratch): `#print axioms` on all 150 declarations of the five files: every one
  `[propext, Classical.choice, Quot.sound]`. No `sorry`, `admit`, `axiom`, `native_decide`, no heartbeat option.
- Twin `twins/NVA1_C_T.lean`: copy of `nontrivial_IsTest3` with the bump replaced by the zero function; exit 1, one
  error, at the non-triviality clause: `twins/NVA1_C_T.lean:21:54: error: unsolved goals ⊢ False`.

## Files read

FROZEN_CRITERIA.md; NVA1_INPUT_LIST.txt (part C); closure_2026_12_10/DRV1_derivation_spine/SPINE.md (rows S2b, S4,
S9, S10c-disc, S14b, checklist); closure_2026_12_10/ELV1_variation_and_bianchi/ELV1_SPINE_PATCH_5.md (Morawetz
lines). Record (fable_independent_2026/lean_2026/): ELV1/Variation.lean, Radial.lean, FRW.lean, Bianchi.lean,
Variation3.lean, FormB3.lean, Nulls3.lean, Domain3.lean, Spherical3.lean, Wave4.lean, Hardy3.lean, Energy4.lean,
Morawetz4.lean, Slice5.lean, Smooth5.lean, Integrate5.lean; ELV2/Monotone.lean, Unique.lean, Wire.lean;
SOB1/Box.lean, Space.lean, Diag.lean, Pointwise.lean, Functional.lean, Link.lean, Witness.lean, Forms.lean, DQ.lean,
H2loc.lean, NirFlux.lean, Lieberman.lean, Exhaust.lean, R3.lean, Unique.lean, Renorm.lean, Torus.lean;
DRV1/Law.lean, Spine.lean, Scale.lean. Git was not used: whether a record file is byte-identical to the list's
origin was not checked; Integrate5.lean, Smooth5.lean and Slice5.lean come from ELV1 A4, after that origin.
