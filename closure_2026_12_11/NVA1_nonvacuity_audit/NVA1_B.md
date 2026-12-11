# NVA1 part B — non-vacuity table (109 names)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Lean files: `NVA1_B.lean` (namespace `NVA1.B`), `NVA1_B2.lean` (namespace `NVA1.B`, the analysis witnesses), twin
`twins/NVA1_B_T.lean`. Paths in the table are relative to `fable_independent_2026/lean_2026/`. "B:" = `NVA1_B.lean`,
"B2:" = `NVA1_B2.lean`. All witnesses are applications of the listed theorem itself to explicit arguments.

Non-zero members used (all in Lean, checked against each theorem's hypotheses by applying the theorem):
`rhoT` (tent max(0, 1 - |y|): continuous, tsupport in the closed unit ball, centre of mass 0 (`rhoT_com`), mass > 0
(`rhoT_mass_pos`)); `rhoO` (odd density rhoT(y) y_0: compact support, mass 0, `rhoO_ne_zero`); `psiB` (smooth bump,
`psiB_zero`: value 1 at 0); `WB` ((1 + |y|)^-3 e_0, `WB_ne_zero`); `PhiN` (radial potential with grad = -V(-c x) for
x != 0, `PhiN_grad`); `ballSphere` (a `StaticSphere` with M(r) = m + r^3, rho = 3/(4 pi) != 0); `bgStatic` (a
`Background` with n = 1, rho_L = -(1 + X), static); `PW` (a `FormB` with kappa = 1/2, X = 541/100); `scrW`
(`P14Screen`, L* = 1); `jointW` (`P16Joint`, R_3 = 1/2, S = clamp(r, 0, 1)); `GmW` (one-face lattice, G = id,
`GmW_poinc`); the KM3 ansatz jets of `ansatz_derivs` at e = m = b = c1 = d = r = 1; `Hs` (symmetric Hessian a + b);
`km1M 1 1 1 1` (KM1's own symmetric matrix). Non-zero facts: `nontrivial_B`, `nontrivial_B2`.

| # | name in list | declaration (file:line) | kind | hypotheses (short) | verdict | Lean witness / proof | note |
|---|---|---|---|---|---|---|---|
| 1 | Assemble.PhiS_contDiff | DRV1/Assemble.lean:196 | theorem | 0 < a0, 0 < R, 0 < G M | PARAMETERS ONLY | B2: `w_PhiS_contDiff` | |
| 2 | Assemble.PhiS_weak | DRV1/Assemble.lean:221 | theorem | params; psi C^3, compact support | WITNESSED | B2: `w_PhiS_weak` (psi = `psiB`) | |
| 3 | Assemble.Wr_continuous | DRV1/Assemble.lean:79 | theorem | 0 < a0, 0 < R; rho continuous, compact support | WITNESSED | B2: `w_Wr_continuous` (rho = `rhoT`) | |
| 4 | Assemble.Wr_decay | DRV1/Assemble.lean:84 | theorem | rho continuous, tsupport in closedBall 0 R, centre of mass 0, 0 < G int rho | WITNESSED | B2: `w_Wr_decay` (`rhoT`) | |
| 5 | Assemble.gN_continuous | DRV1/Assemble.lean:40 | theorem | rho continuous, compact support | WITNESSED | B2: `w_gN_continuous` (`rhoT`) | |
| 6 | Assemble.qumond_field_continuous | DRV1/Assemble.lean:55 | theorem | 0 < a0; rho continuous, compact support | WITNESSED | B2: `w_qumond_field_continuous` (`rhoT`) | |
| 7 | Assemble.qumond_weak_solve | DRV1/Assemble.lean:302 | theorem | as Wr_decay; psi C^3 compact support | WITNESSED | B2: `w_qumond_weak_solve` (`rhoT`, `psiB`) | |
| 8 | Cosmo.Y_gating | DRV1/Cosmo.lean:52 | theorem | none | NO HYPOTHESES | - | |
| 9 | Cosmo.ac2q_frw_stress_zero | DRV1/Cosmo.lean:47 | theorem | none | NO HYPOTHESES | - | |
| 10 | Cosmo.conserved_comoving | DRV1/Cosmo.lean:23 | theorem | a > 0, n, a differentiable, n' = -3 (a'/a) n for all t | WITNESSED | B: `w_conserved_comoving` (a = e^t, n = e^(-3t)) | |
| 11 | Cosmo.counted_once | DRV1/Cosmo.lean:69 | theorem | 0 < Mb, 0 <= X | PARAMETERS ONLY | B: `w_counted_once` (X = 541/100) | |
| 12 | Cosmo.counted_once_value | DRV1/Cosmo.lean:75 | theorem | none | NO HYPOTHESES | - | |
| 13 | Cosmo.friedmann_share | DRV1/Cosmo.lean:57 | theorem | 0 < G, H0, a; H^2 = Friedmann | PARAMETERS ONLY | B: `w_friedmann_share` (H = sqrt(8 pi/3)) | |
| 14 | Cosmo.frw_dust_QX17B | DRV1/Cosmo.lean:40 | theorem | 0 < mu, K, a | PARAMETERS ONLY | B: `w_frw_dust_QX17B` | |
| 15 | Cosmo.omega_m_share | DRV1/Cosmo.lean:66 | theorem | none (implicit reals) | NO HYPOTHESES | - | |
| 16 | Cosmo.vstar_scaling | DRV1/Cosmo.lean:78 | theorem | 0 < v0, H0, H1; H1 <= H2 | PARAMETERS ONLY | B: `w_vstar_scaling` | |
| 17 | DRV1.BP | DRV1/BiPotential.lean:26 | namespace (module DRV1/BiPotential.lean) | - | NO HYPOTHESES | - | not a statement; recorded as a namespace |
| 18 | DRV1.BP.x | - | naming placeholder (SPINE.md:80 legend), not a Lean constant | - | NO HYPOTHESES | - | not a statement |
| 19 | DRV1.CC.chain_closure | DRV1/ChainClosure.lean:45 | theorem | P : FormB, f, S : StaticSphere, Bg : Background, rho_Lambda constant (P8), P14Screen, P16Joint | WITNESSED | B: `w_chain_closure` (`PW`, `ballSphere`, `bgStatic`, `scrW`, `jointW`) | rho_Lambda constant by design (P8). Residual antecedents (R3-H, R4-H, KM3 equations, Eddington balance) sit inside conjuncts, not as hypotheses. See finding F2: every Background member with n(0) > 0 has rho_L < 0 |
| 20 | DRV1.CC.chain_closure_muK | DRV1/ChainClosureMuK.lean:25 | theorem | same as chain_closure | WITNESSED | B: `w_chain_closure_muK` (canonical footing) | as row 19 |
| 21 | DRV1.CL | DRV1/Closure.lean:14 | namespace | - | NO HYPOTHESES | - | not a statement |
| 22 | DRV1.CL.x | - | naming placeholder | - | NO HYPOTHESES | - | not a statement |
| 23 | DRV1.FBM | DRV1/FormBMass.lean:22 | namespace | - | NO HYPOTHESES | - | not a statement |
| 24 | DRV1.FormB.x | - | naming placeholder (SPINE.md:82) | - | NO HYPOTHESES | - | not a statement |
| 25 | DRV1.G8b.x | - | naming placeholder | - | NO HYPOTHESES | - | not a statement |
| 26 | DRV1.LAT.x | - | naming placeholder | - | NO HYPOTHESES | - | not a statement |
| 27 | DRV1.MS | DRV1/MassShift.lean:25 | namespace | - | NO HYPOTHESES | - | not a statement |
| 28 | DRV1.P14Screen | DRV1/Rules.lean:24 | structure : Type (fields Lstar, 0 < Lstar) | 0 < Lstar | PARAMETERS ONLY | B: `scrW` | its Prop field is one real inequality; model `scrW` |
| 29 | DRV1.P14Screen.x | - | naming placeholder (SPINE.md:81) | - | NO HYPOTHESES | - | not a statement |
| 30 | DRV1.P16Joint.x | - | naming placeholder (SPINE.md:81) | - | NO HYPOTHESES | - | not a statement |
| 31 | DRV1.StaticSphere.newton_limit | DRV1/Spine.lean:134 | theorem | S : StaticSphere G a0; 0 < G, a0, r | WITNESSED | B: `w_newton_limit` (`ballSphere`, rho != 0) | |
| 32 | DRV1.VAR.variational_lattice_existsUnique | DRV1/Variational.lean:25 | theorem | w > 0; Poinc (P o G_k) | WITNESSED | B: `w_variational_lattice_existsUnique` (`GmW`, P = id, g = c = e_0) | |
| 33 | DRV1.name | - | naming placeholder (SPINE.md:80) | - | NO HYPOTHESES | - | not a statement |
| 34 | G8b.Cont_chain | DRV1/G8bChain.lean:301 | theorem (`DRV1.G8b.H2N5.Cont_chain`) | 0 < K; 0 <= T <= K^-1 (T a unit); c0 <= G | WITNESSED | B: `w_Cont_chain` (E = W = C, J = id, T = 1, G = 1) | no constant `DRV1.G8b.Cont_chain` exists (checked with `#check`); the name resolves only to H2N5's |
| 35 | G8b.H2N5.C1_chain | DRV1/G8bChain.lean:181 | theorem | 0 < K; D injective; F, Ai PosDef; K^-1 F - Ai PSD; c0 <= g | WITNESSED | B: `w_C1_chain` (2 cells, D = F = Ai = S = 1) | |
| 36 | G8b.H2N5.C2_chain_from_Y | DRV1/G8bChain.lean:225 | theorem | 0 < K; D injective; w > 0; abs Y < 1; c0 <= g | WITNESSED | B: `w_C2_chain_from_Y` (Y = 1/2) | |
| 37 | G8b.H2N5.Cont_chain | DRV1/G8bChain.lean:301 | theorem | as row 34 | WITNESSED | B: `w_Cont_chain` | |
| 38 | G8b.x | - | naming placeholder | - | NO HYPOTHESES | - | not a statement |
| 39 | Health.KQ2_nonneg | DRV1/Health.lean:28 | theorem | none | NO HYPOTHESES | - | |
| 40 | Health.KQ_taylor | DRV1/Health.lean:23 | theorem | none | NO HYPOTHESES | - | |
| 41 | Health.critA_outside_cone | DRV1/Health.lean:106 | theorem | dx != 0 | PARAMETERS ONLY | B: `w_critA_outside_cone` | |
| 42 | Health.g8b_one_cell | DRV1/Health.lean:112 | theorem | 0 < K, w, c0; d != 0; 1 <= M; c0 <= g | PARAMETERS ONLY | B: `w_g8b_one_cell` (M = 2) | |
| 43 | Health.kin_entries | DRV1/Health.lean:32 | theorem | 0 < a, K, Nb; H != 0; eta = 0 | PARAMETERS ONLY | B: `w_kin_entries` | eta = 0 by design (beta = 0 route) |
| 44 | Health.no_closed_chain | DRV1/Health.lean:101 | theorem | d >= 0 on s; some d > 0 | WITNESSED | B: `w_no_closed_chain` (d = (1, 2)) | |
| 45 | Health.sigma_eliminated | DRV1/Health.lean:47 | theorem | 0 < a, K, Nb; H != 0; k != 0; 0 <= gL | PARAMETERS ONLY | B: `w_sigma_eliminated` | |
| 46 | Health.tau_advances | DRV1/Health.lean:82 | theorem | u timelike future, k causal future | PARAMETERS ONLY | B: `w_tau_advances` (u = (2,1,0,0), k = (1,1,0,0), null k) | |
| 47 | Health.tensor_minkowski | DRV1/Health.lean:75 | theorem | 0 < K | PARAMETERS ONLY | B: `w_tensor_minkowski` | |
| 48 | LAT.formB_lattice_EL | DRV1/Lattice.lean:292 | theorem | u a global minimiser of latE fB | WITNESSED | B: `w_formB_lattice_EL` (u from `formB_lattice_existsUnique` on `GmW`) | |
| 49 | LAT.formB_lattice_existsUnique | DRV1/Lattice.lean:261 | theorem | w > 0; Poinc G | WITNESSED | B: `w_formB_lattice_existsUnique` (`GmW`, g = c = e_0) | |
| 50 | LAT.x | - | naming placeholder | - | NO HYPOTHESES | - | not a statement |
| 51 | PNDerive.EL_n_formula | DRV1/PNDerive.lean:159 | theorem | n, zeta, Nf, Zf with derivatives N1, Z1, N2, Z2 at r; Nf r = N1, Zf r = Z1 | WITNESSED | B: `w_EL_n_formula` (KM3 ansatz, non-constant) | |
| 52 | PNDerive.EL_z_formula | DRV1/PNDerive.lean:171 | theorem | as row 51 | WITNESSED | B: `w_EL_z_formula` | |
| 53 | PNDerive.R3_conformal | DRV1/PNDerive.lean:82 | theorem | H symmetric | WITNESSED | B: `w_R3_conformal` (`Hs`) | |
| 54 | PNDerive.accel_sq | DRV1/PNDerive.lean:91 | theorem | none | NO HYPOTHESES | - | |
| 55 | PNDerive.ansatz_derivs | DRV1/PNDerive.lean:191 | theorem | r != 0 | PARAMETERS ONLY | B: `w_ansatz_derivs` | |
| 56 | PNDerive.beta_from_action | DRV1/PNDerive.lean:251 | theorem | alpha != 2, m != 0, r != 0; (m^2/r^2) eqN = 0, (m^2/r^2) eqZ = 0 at gamma = 1 | PARAMETERS ONLY | B: `w_beta_from_action` (alpha = 0, b = 0, d = -1/4) | does not use `coeff2_zero` |
| 57 | PNDerive.christoffel_conformal | DRV1/PNDerive.lean:56 | theorem | none | NO HYPOTHESES | - | |
| 58 | PNDerive.coeff2_limit | DRV1/PNDerive.lean:228 | theorem | u continuous, u 0 = 0 | WITNESSED | B: `w_coeff2_limit` (u = id, C = (1,2,3)) | |
| 59 | PNDerive.coeff2_zero | DRV1/PNDerive.lean:240 | theorem | u continuous, u 0 = 0; e^u (e^2 C2 + e^3 C3 + e^4 C4) = 0 for all small e != 0 | DEGENERATE | B: `degenerate_coeff2_zero` (hypothesis forces C2 = C3 = C4 = 0); `degenerate_coeff2_zero_on_ansatz`; `w_coeff2_zero` (the zero triple meets it) | F1. On KM3's ansatz at `beta_one`'s solution the e^3 coefficient is m^3 (alpha - 2)^2/(2 r^3) != 0, so the hypothesis never holds for the field equations it is meant for. SPINE row S12d (PROVED, PARTIAL) cites it without this |
| 60 | PNDerive.density_static | DRV1/PNDerive.lean:97 | theorem | none | NO HYPOTHESES | - | |
| 61 | PNDerive.extrinsic_static | DRV1/PNDerive.lean:38 | theorem | N != 0; dtg = DN1 = DN2 = 0 | PARAMETERS ONLY | B: `w_extrinsic_static` | the zeros are the statement's design (static, shift-free) |
| 62 | PNDerive.ibp_radial | DRV1/PNDerive.lean:137 | theorem | r != 0; derivatives of n, zeta, Z at r; Z r = Z1 | WITNESSED | B: `w_ibp_radial` (KM3 ansatz) | |
| 63 | PNDerive.linear_symbols | DRV1/PNDerive.lean:263 | theorem | none | NO HYPOTHESES | - | |
| 64 | PNDerive.radial_jets | DRV1/PNDerive.lean:112 | theorem | r != 0; abs x = r | PARAMETERS ONLY | B: `w_radial_jets` (x = (1,0,0)) | |
| 65 | PNDerive.ricci_trace | DRV1/PNDerive.lean:74 | theorem | H symmetric | WITNESSED | B: `w_ricci_trace` (`Hs`) | |
| 66 | PNDerive.series_n | DRV1/PNDerive.lean:211 | theorem | r != 0 | PARAMETERS ONLY | B: `w_series_n` | |
| 67 | PNDerive.series_z | DRV1/PNDerive.lean:219 | theorem | r != 0 | PARAMETERS ONLY | B: `w_series_z` | |
| 68 | PNX1.TQ_zero_at_one | PNX1/Stress.lean:36 | theorem | none | NO HYPOTHESES | - | |
| 69 | PNX1.charge_zero_at_one | PNX1/Stress.lean:46 | theorem | none | NO HYPOTHESES | - | |
| 70 | PNX1.derived_zero_at_c14_zero | PNX1/Extract.lean:88 | theorem | none | NO HYPOTHESES | - | |
| 71 | PNX1.fj_undefined_at_action | PNX1/Extract.lean:83 | theorem | none | NO HYPOTHESES | - | |
| 72 | PNX1.khronon_alpha2_eq_closed | PNX1/Extract.lean:69 | theorem | c2 != 0, c14 != 2 | PARAMETERS ONLY | B: `w_khronon_alpha2_eq_closed` | |
| 73 | PNX1.khronon_vs_km3 | PNX1/Extract.lean:76 | theorem | c2 != 0, c14 != 2 | PARAMETERS ONLY | B: `w_khronon_vs_km3` | |
| 74 | PNX1.rhoQ_formula | PNX1/Stress.lean:40 | theorem | K != 0 | PARAMETERS ONLY | B: `w_rhoQ_formula` | |
| 75 | PNX1.static_ppn_unique | PNX1/Extract.lean:29 | theorem (iff) | none | NO HYPOTHESES | - | |
| 76 | PNX1.xx_consistent | PNX1/Extract.lean:64 | theorem | none | NO HYPOTHESES | - | |
| 77 | PNX1.zetas_zero | PNX1/Extract.lean:53 | theorem | gamma = beta = 1, xi = 0, k = (4,2,6); Will's map | PARAMETERS ONLY | B: `w_zetas_zero` | |
| 78 | PPN.alpha2_bps_vs_fj | DRV1/PPN.lean:106 | theorem | c2 != 0, 2 - ac != 0 | PARAMETERS ONLY | B: `w_alpha2_bps_vs_fj` | |
| 79 | PPN.beta_control | DRV1/PPN.lean:94 | theorem | ac != 2; eqN = eqZ = 0 at gamma = 2 | PARAMETERS ONLY | B: `w_beta_control` (b = 1/2, d = -1) | |
| 80 | PPN.beta_one | DRV1/PPN.lean:71 | theorem | ac != 2; eqN = eqZ = 0 at gamma = 1 | PARAMETERS ONLY | B: `w_beta_one` (b = 0, d = -1/4) | |
| 81 | PPN.beta_readoff | DRV1/PPN.lean:82 | theorem (iff) | none | NO HYPOTHESES | - | |
| 82 | PPN.beta_value | DRV1/PPN.lean:89 | theorem | as beta_one | PARAMETERS ONLY | B: `w_beta_value` | |
| 83 | PPN.mercury | DRV1/PPN.lean:119 | theorem | none | NO HYPOTHESES | - | |
| 84 | PPN.newton_constant | DRV1/PPN.lean:53 | theorem | k != 0, ac != 2 | PARAMETERS ONLY | B: `w_newton_constant` | |
| 85 | PPN.nordtvedt | DRV1/PPN.lean:113 | theorem | c2 != 0 | PARAMETERS ONLY | B: `w_nordtvedt` | |
| 86 | PPN.screen_ppn | DRV1/PPN.lean:123 | theorem | 0 < a0, 0 < gN | PARAMETERS ONLY | B: `w_screen_ppn` | |
| 87 | PPN.static_linear | DRV1/PPN.lean:31 | theorem (iff) | k != 0, ac != 2 | PARAMETERS ONLY | B: `w_static_linear` | |
| 88 | Perturb.cdm_reduction | DRV1/Perturb.lean:36 | theorem | none | NO HYPOTHESES | - | |
| 89 | Perturb.eds_decaying | DRV1/Perturb.lean:102 | theorem | 0 < t | PARAMETERS ONLY | B: `w_eds_decaying` | |
| 90 | Perturb.eds_growing | DRV1/Perturb.lean:82 | theorem | 0 < t | PARAMETERS ONLY | B: `w_eds_growing` | |
| 91 | Perturb.gated_equations | DRV1/Perturb.lean:58 | theorem | none | NO HYPOTHESES | - | |
| 92 | Perturb.omega_share | DRV1/Perturb.lean:68 | theorem (iff) | 0 < h2, 0 < r100 | PARAMETERS ONLY | B: `w_omega_share` | |
| 93 | Perturb.poisson_source | DRV1/Perturb.lean:64 | theorem | rhoc = X rhob | PARAMETERS ONLY | B: `w_poisson_source` | |
| 94 | Perturb.pressure_bound | DRV1/Perturb.lean:42 | theorem | 0 <= cs2 <= 1e-9 | PARAMETERS ONLY | B: `w_pressure_bound` (cs2 = 1e-10) | |
| 95 | Perturb.y_gating_linear | DRV1/Perturb.lean:50 | theorem | none | NO HYPOTHESES | - | |
| 96 | SKY1.lam_par | SKY1.lean:85 | theorem | 0 < x | PARAMETERS ONLY | B: `w_lam_par` | |
| 97 | Scalar.dispersion_is_det | DRV1/Scalar.lean:100 | theorem (iff) | eps != 0, r != 0 | PARAMETERS ONLY | B: `w_dispersion_is_det` | |
| 98 | Scalar.ghost_if_eps_neg | DRV1/Scalar.lean:113 | theorem | -2/3 < eps < 0 | PARAMETERS ONLY | B: `w_ghost_if_eps_neg` (eps = -1/3) | |
| 99 | Scalar.km1_rows | DRV1/Scalar.lean:48 | theorem | none | NO HYPOTHESES | - | |
| 100 | Scalar.km1_symmetric | DRV1/Scalar.lean:58 | theorem | none | NO HYPOTHESES | - | |
| 101 | Scalar.quad_EL | DRV1/Scalar.lean:62 | theorem | M symmetric | WITNESSED | B: `w_quad_EL` (M = `km1M 1 1 1 1`, v = (1,2,3)) | |
| 102 | Scalar.reduced_scalar | DRV1/Scalar.lean:82 | theorem | k, eps, r != 0 | PARAMETERS ONLY | B: `w_reduced_scalar` | |
| 103 | Scalar.scalar_healthy | DRV1/Scalar.lean:90 | theorem | 0 < eps; 0 < alpha < 2 | PARAMETERS ONLY | B: `w_scalar_healthy` | |
| 104 | Solve2.gN_ne_zero_far | DRV1/Solve2.lean:128 | theorem | rho as Wr_decay; 2R <= abs x; abs x^2 above a bound | WITNESSED | B2: `w_gN_ne_zero_far` (`rhoT`, x = t e_0) | |
| 105 | Solve2.grad_kernel_identity | DRV1/Solve2.lean:344 | theorem | psi C^3, compact support | WITNESSED | B2: `w_grad_kernel_identity` (`psiB`) | |
| 106 | Solve2.newtonPot_zero_monopole | DRV1/Solve2.lean:145 | theorem | rho continuous, compact support, int rho = 0 | WITNESSED | B2: `w_newtonPot_zero_monopole` (`rhoO`, not zero) | |
| 107 | Solve2.null_no_go | DRV1/Solve2.lean:30 | theorem (no-go) | 0 < a0, 0 < c; grad Phi = -V(-c x) at every x != 0 | WITNESSED | B2: `w_null_no_go` (Phi = `PhiN`, `PhiN_grad`) | the no-go is about an existing potential, not an empty class |
| 108 | Solve2.phiW_integrable | DRV1/Solve2.lean:293 | theorem | W continuous, abs W <= C/(1 + abs y)^3 | WITNESSED | B2: `w_phiW_integrable` (`WB`) | |
| 109 | Solve2.phiW_weak | DRV1/Solve2.lean:471 | theorem | as row 108; psi C^3 compact support | WITNESSED | B2: `w_phiW_weak` (`WB`, `psiB`) | |

## Counts (109)

| verdict | count |
|---|---|
| NO HYPOTHESES | 37 (of which 14 are namespaces or naming placeholders, not statements: rows 17, 18, 21-27, 29, 30, 33, 38, 50; and row 28 is a structure counted under PARAMETERS ONLY) |
| PARAMETERS ONLY | 40 |
| WITNESSED | 31 |
| DEGENERATE | 1 (row 59, `PNDerive.coeff2_zero`) |
| EMPTY | 0 |
| CONDITIONAL ON AN OPEN ITEM | 0 |
| NOT DECIDED | 0 |

ROW TEXT TO CHECK flags: 0 (no CONDITIONAL entry). Row 59 (DEGENERATE) is cited in SPINE row S12d, whose word is
PROVED (PARTIAL ...); that row's prose ("on KM3's ansatz ... O(e^2) = (m^2/r^2) eqN, eqZ, so `beta_one` rests on
derived equations") is not wrong in itself, but `coeff2_zero` as stated applies only to the zero series; the
derivation goes through `beta_from_action`, which takes the order-e^2 equations directly as hypotheses.

## Findings

F1 (DEGENERATE, row 59). `DRV1.coeff2_zero` (DRV1/PNDerive.lean:240) assumes that
exp(u e) (e^2 C2 + e^3 C3 + e^4 C4) = 0 for every e != 0 near 0 and concludes C2 = 0. `NVA1.B.degenerate_coeff2_zero`
proves that the hypothesis forces C2 = C3 = C4 = 0: the only coefficient triple meeting it is zero. On KM3's ansatz
at the solution `beta_one` gives (b = 0, d = (alpha - 2)/8, gamma = 1), the e^3 coefficient of `series_n` is
m^3 (alpha - 2)^2 / (2 r^3), non-zero for alpha != 2, m != 0 (`NVA1.B.degenerate_coeff2_zero_on_ansatz`). So
`coeff2_zero` cannot be applied to the field equations it is written for. `beta_from_action` and `beta_one` do not
use it (they take the e^2 equations as hypotheses) and are PARAMETERS ONLY with a numeric instance.

F2 (beside the table, not a verdict change). `DRV1.Background` (DRV1/Spine.lean:196), a hypothesis of rows 19-20,
asks a(t) > 0 at every real t. `NVA1.B.empty_background_with_matter_and_nonneg_lambda`: for G > 0, X > -1 and
rho_L >= 0, every member has n(0) <= 0 (with matter, z = a^(3/2) has |z'| >= sqrt(9 k (1 + X) n(0)/4) > 0 at all
times, so z reaches 0 in finite time; proof by the mean value theorem and the intermediate value theorem). The record's
consistency witness `Background.exists_bg` (cited in SPINE S1) is de Sitter with n = 0. The class is not trivial:
`bgStatic` (n = 1, rho_L = -(1 + X), H = 0) is a member, and rows 19-20 are WITNESSED with it. But no member has
positive matter with rho_L >= 0, so the conjunct S13 of `chain_closure` (and `Background.dust`, `Background.expansion`,
cited by SPINE S13a, S13c; outside part B) says nothing about an expanding universe with baryons and rho_L >= 0.
Reported for the lead and DRV1; this lane changes no word.

## SC2: Prop-valued structures / definitions used as hypotheses (part B)

| object | kind | where proved or modelled |
|---|---|---|
| `DRV1.LAT.Poinc` (DRV1/Lattice.lean:139) | `def ... : Prop` | NVA1_B `GmW_poinc`; the composed form in `w_variational_lattice_existsUnique` |
| `DRV1.FormB` (DRV1/Spine.lean:28) | structure : Type with Prop fields | record `FormB.consistent` (Spine.lean); lane `PW` |
| `DRV1.StaticSphere` (DRV1/Spine.lean:101) | structure : Type with Prop fields | record `StaticSphere.pointMass` (rho = 0); lane `ballSphere` (rho = 3/(4 pi)) |
| `DRV1.Background` (DRV1/Spine.lean:196) | structure : Type with Prop fields | record `Background.exists_bg` (n = 0); lane `bgStatic` (n = 1, rho_L < 0); F2 |
| `DRV1.P14Screen` (DRV1/Rules.lean:24) | structure : Type | lane `scrW` |
| `DRV1.P16Joint` (DRV1/Rules.lean:58) | structure : Type with Prop fields | record `FPC1_A5.jointInst` (closure_2026_12_10/FPC1_first_principles_chain/FPC1_A5.lean:514, not re-checked here); lane `jointW` |
| `Matrix.PosDef`, `Matrix.PosSemidef`, `HasCompactSupport`, `ContDiff`, `HasDerivAt`, operator order on `W →L[ℂ] W` | Mathlib | instances in `w_C1_chain`, `w_C2_chain_from_Y`, `w_Cont_chain`, B2 witnesses |

No named Prop that the record lists as open or cited appears as a hypothesis of a part B theorem.

## SC3: hypotheses restricting a point to a record-defined set

| theorem | restriction | non-empty by |
|---|---|---|
| Wr_decay, qumond_weak_solve, gN_ne_zero_far | tsupport rho in closedBall 0 R; centre of mass 0; G int rho > 0 | `rhoT_tsupport`, `rhoT_com`, `rhoT_mass_pos` |
| gN_ne_zero_far | 2R <= abs x and abs x^2 above 603 abs G int abs rho R^2/(G int rho) | x = t e_0 in `w_gN_ne_zero_far` |
| null_no_go | x != 0 (the class of Phi) | `PhiN_grad` |
| radial_jets | x on the sphere of radius r | x = (1, 0, 0), r = 1 |
| StaticSphere fields | r > 0 | `ballSphere` |
| C2_chain_from_Y | abs Y < 1 per row | Y = 1/2 |

## Compile and axioms

Compiled one file at a time with the lane's `compile.sh` into a scratch folder outside the repository (DRV1/PNDerive.lean
recompiled from source first, since its compiled file was older than its source; the other record modules from the
record's build, SKY1 from source): `NVA1_B2.lean` exit 0, `NVA1_B.lean` exit 0, `twins/NVA1_B_T.lean` exit 1 as
required. `#print axioms` on all 117 declarations of the two files: every one `[propext, Classical.choice,
Quot.sound]`. No `sorry`, `admit`, `axiom`, `native_decide`, no heartbeat option.

Twin: `twins/NVA1_B_T.lean` copies `bgStatic` with n := 0 (rho_L := 0) as `bgZero`; the `chain_closure` application
still compiles (the zero element is a member), and `nontrivial_B_twin : (bgZero 1 1 (541/100)).n 0 = 1 := rfl`
fails: "Not a definitional equality: the left-hand side (bgZero 1 1 (541 / 100)).n 0 is not definitionally equal
to the right-hand side 1".

## Files read (SHA-256, first 16 hex digits; not compared with origin in this part, no git used)

```
4643d9b6f05f7e5c  closure_2026_12_11/NVA1_nonvacuity_audit/FROZEN_CRITERIA.md
f89e1630c76d69b2  closure_2026_12_11/NVA1_nonvacuity_audit/NVA1_INPUT_LIST.txt
783931843209e688  closure_2026_12_10/DRV1_derivation_spine/SPINE.md
abddfadf63e07743  fable_independent_2026/lean_2026/DRV1/Assemble.lean
84b8865506e61faf  fable_independent_2026/lean_2026/DRV1/Solve2.lean
709da82910c62327  fable_independent_2026/lean_2026/DRV1/Cosmo.lean
e9afd585c0088e04  fable_independent_2026/lean_2026/DRV1/Perturb.lean
550980dd6d308736  fable_independent_2026/lean_2026/DRV1/Health.lean
b44fa6ae6eaf4c48  fable_independent_2026/lean_2026/DRV1/Scalar.lean
5a5699159e265e62  fable_independent_2026/lean_2026/DRV1/PPN.lean
c0e732ac6ff6430a  fable_independent_2026/lean_2026/DRV1/PNDerive.lean
02537d39920273d1  fable_independent_2026/lean_2026/DRV1/Variational.lean
06738a5841aa6c86  fable_independent_2026/lean_2026/DRV1/Lattice.lean
a8f0be56b34e4b67  fable_independent_2026/lean_2026/DRV1/ChainClosure.lean
57382dcc7824cc84  fable_independent_2026/lean_2026/DRV1/ChainClosureMuK.lean
f67c216fc3be6b92  fable_independent_2026/lean_2026/DRV1/G8bChain.lean
c7d753dd693c8e7b  fable_independent_2026/lean_2026/DRV1/Rules.lean
ba25f74e66ef36c7  fable_independent_2026/lean_2026/DRV1/Spine.lean
47977d20e4017c54  fable_independent_2026/lean_2026/DRV1/Law.lean
1adaf7934d4faae5  fable_independent_2026/lean_2026/DRV1/Newton.lean
7b547c1f84068bef  fable_independent_2026/lean_2026/DRV1/Split.lean
ebe29e772336ab98  fable_independent_2026/lean_2026/DRV1/BiPotential.lean
e126638917990934  fable_independent_2026/lean_2026/DRV1/Closure.lean
a300be2ccea15163  fable_independent_2026/lean_2026/DRV1/FormBMass.lean
df534a866fad11a1  fable_independent_2026/lean_2026/DRV1/MassShift.lean
54a3e5d507e2b240  fable_independent_2026/lean_2026/PNX1/Stress.lean
902d83566e19d3bd  fable_independent_2026/lean_2026/PNX1/Extract.lean
e7cfe17cdf7bae75  fable_independent_2026/lean_2026/SKY1.lean
```

Law, Newton, Split, BiPotential, Closure, FormBMass, MassShift were read only in part (definitions and namespace lines).

## Limits

A witness shows a theorem is not empty; it does not show the hypotheses describe nature. PARAMETERS ONLY instances
are numeric and are not footing values. `PW` uses G = c = H0 = 1 as placeholders (kappa = 1/2, X = 5.41 as fitted).
