# DRV1 — the derivation spine of form B, step by step

Lane DRV1, 2026-12-10. Lean modules: `fable_independent_2026/lean_2026/DRV1/` (Law, Field, Scale, Phantom, Lensing,
Solar, Cosmo, Spine; addendum A1: Health, PPN, Disc, Perturb). Library `DRV1`; `lake build DRV1` passes. Postulate
names follow `POSTULATES.md`.

Addendum A1 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A1.md`, origin eb88293e48) formalized the four
steps the record did numerically: S10c-disc, S12d, S13d, S14b. Each is now **PROVED (PARTIAL)** with its exact
residual named in its row.

ELV2 patch (lane ELV2, `../ELV2_3d_uniqueness/ELV2_SPINE_PATCH.md`), applied here: row S10c-disc cites the separate
Lean library `ELV2` for uniqueness on boxes (Dirichlet data); its word and the counts are unchanged, its residual
narrows. `../ELV2_3d_uniqueness/elv2_axioms.out` shows every ELV2 theorem clean.

ELV1 patches (lane ELV1; patch 1 origin 1bdff3083a, `ELV1_SPINE_PATCH.md`; patch 2 origin 8b769849bc,
`ELV1_SPINE_PATCH_2.md`, the 3-D variation on boxes), applied here: S2b and S9 now cite theorems of
the separate Lean library `ELV1` (which imports DRV1's Law, Field, Scale and Spine unchanged). They are referenced
by name (`ELV1.x`, `ELV1.FRW.x`), not copied; `drv1_elv1_axioms.out` (from `DRV1_ELV1_Axioms.lean`, which imports
both libraries) shows every cited constant clean.

Naming: `Module.name` (Law, Field, Scale, Phantom, Lensing, Solar, Cosmo, Health, PPN, Disc, Perturb) is the Lean
constant `DRV1.name`;
`FormB.x`, `StaticSphere.x` and `Background.x` are `DRV1.FormB.x` and so on.

Status words:
- PROVED: a Lean theorem from the postulates named.
- PROVED (PARTIAL: residual): Lean theorems for the step's content, with the named residual taken as hypotheses or
  left to the record's numerics.
- POSTULATE / POSTULATE-FITTED: a named premise.
- NOT FORMALIZED (why): a step the chain needs that Lean does not check.

Every theorem below depends only on `propext`, `Classical.choice`, `Quot.sound` (`drv1_axioms.out`).

## 1. The steps

| step | statement | Lean theorem(s) | status | rests on |
|---|---|---|---|---|
| S1 | the postulate set is consistent | `FormB.consistent`, `StaticSphere.pointMass`, `Background.exists_bg` | PROVED | - |
| S2a | the radial density (a0^2/8 pi G) F(g^2/a0^2) has g-derivative mu(g/a0) g / (4 pi G) | `Law.flux_from_F` | PROVED | P1 |
| S2b | the field equation is the action's Euler-Lagrange equation (spherical: d/dr[r^2 mu g] = 4 pi G r^2 rho; 3-D: div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho) | spherical: `ELV1.first_variation`, `ELV1.first_variation_EL`, `ELV1.fundamental_lemma`, `ELV1.stationary_iff_EL`, `ELV1.Lrad_hasDeriv`, `ELV1.radial_stationary_iff`, `ELV1.EL_of_stationary`; 3-D: `ELV1.D3.first_variation3`, `ELV1.D3.div_step`, `ELV1.D3.fundamental_lemma3`, `ELV1.D3.stationary3_iff`, `ELV1.D3.formB_stationary3_iff`, `ELV1.D3.flux_eq`; link: `ELV1.D3.spherical_consistency` (was the field `StaticSphere.EL`) | **PROVED (PARTIAL: boxes only, from Mathlib's divergence theorem; points with grad phi = 0 not covered)** (ELV1 patches 1 and 2). Spherical: the radial action is stationary on [a, b] iff DRV1's P-EL holds (phi C^2, phi' > 0, rho continuous). 3-D: on any box in R^3, form B's static functional is stationary iff div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho at every interior point (phi C^2, grad phi != 0 on the box, rho continuous); the spherical equation is its radial case. mu = F'(x^2) = x/(1 + x); the 2 from d abs(grad phi)^2 turns 8 pi G into 4 pi G (`ELV1.D3.flux_eq`). | P1 |
| S2c | spherical Gauss step: mu(g/a0) g = g_N at every r > 0 | `Field.gauss_flux_deriv`, `Field.gauss_form` | PROVED | P2, P3, P4 |
| S3 | F'(x^2) = mu(x) = x/(1 + x) | `Law.F_hasDeriv`, `Law.muB_eq_Fprime` | PROVED | P1 |
| S4 | mu(g/a0) g = g_N iff g = nu(g_N/a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), iff g^2/(a0+g) = g_N | `Law.muB_inv_iff`, `Law.nuB_root`, `Law.law_iff_nu`, `Law.gauss_iff_law`, `Field.spherical_law`, `Field.spherical_law_rule4`, `StaticSphere.law`, `StaticSphere.law_rule4`, `ELV1.law_of_stationary` | PROVED: **nu is DERIVED from the action in spherical symmetry**; the action's F is postulated. P2 is not needed in spherical symmetry (`ELV1.staticSphereOfStationary` builds a `StaticSphere` whose `EL` field is proved) | P1, P3, P4 (P2 now a theorem here) |
| S5 | Newtonian limit: 1 <= nu(y) <= 1 + 1/y, nu -> 1; 0 <= g - g_N <= a0 | `Law.nuB_ge_one`, `Law.nuB_newton_bound`, `Law.nuB_newton`, `Law.newton_excess`, `StaticSphere.newton_limit` | PROVED | S4 |
| S6 | deep limit: nu(y) sqrt y = sqrt y/2 + sqrt(y/4 + 1) -> 1; g = [nu sqrt y] sqrt(g_N a0) | `Law.nuB_mul_sqrt`, `Law.nuB_deep`, `Law.deep_form`, `StaticSphere.deep` | PROVED | S4 |
| S7 | BTFR: (r g)^2 -> G M a0 for a point mass, on either footing | `Scale.btfr`, `Scale.btfr_tied`, `FormB.btfr_limit` | PROVED | S6, P5-P7 |
| S8a | units fix the tie's exponents (1, 1/2, 1/2) | `Scale.dim_unique` | PROVED | P5 (monomial premise) |
| S8b | ALT: a0 = kappa c sqrt(G rho_crit) = c H0 / (2 sqrt(8 pi/3)), with 5.7888 < 2 sqrt(8 pi/3) < 5.7889 | `Scale.a0_alt_general`, `Scale.a0_alt_footing`, `Scale.Zfoot_eq`, `Scale.Z_bounds`, `FormB.a0_alt_value` | PROVED | P5, **P6 (FITTED)**, P7 alt |
| S8c | CANONICAL: a0 = sqrt(Omega_L) c H0 / (2 sqrt(8 pi/3)); ratio to alt = sqrt(Omega_L) for any kappa > 0 | `Scale.a0_canonical_general`, `Scale.a0_canonical_footing`, `Scale.footing_ratio`, `FormB.a0_canonical_value`, `FormB.footings_ratio` | PROVED | P5, **P6 (FITTED)**, P7 canonical |
| S8d | Lambda form: a0 = c^2 sqrt(Lambda / 32 pi) | `Scale.a0_lambda_form`, `FormB.a0_lambda_value` | PROVED | P5, P6 |
| S8e | kappa is a0 / (c sqrt(G rho)): nothing fixes its value | `Scale.kappa_of_a0` | PROVED (a statement that kappa is free) | P5 |
| S9 | a0 constant (AZT1) | `Scale.rho_const_of_bianchi`, `Scale.a0_const`; in `FormB` a0 is a coefficient; on flat FRW: `ELV1.FRW.christoffel`, `ELV1.FRW.conservation_iff`, `ELV1.FRW.lambda_rho_const`, `ELV1.FRW.lambda_a0_const`; Bianchi: `ELV1.FRW.ricci`, `ELV1.FRW.einstein`, `ELV1.FRW.bianchi_frw`, `ELV1.FRW.conservation_of_einstein`, `ELV1.FRW.lambda_const_of_einstein`, `ELV1.FRW.a0_const_of_einstein`; converse: `ELV1.FRW.rho_varies`, `ELV1.FRW.a0_varies` | **PROVED (flat FRW; ELV1)**: Christoffel symbols from the metric; nabla_mu T^{mu nu} = 0 iff rho' + 3H(rho + p) = 0; nabla_mu G^{mu nu} = 0 (contracted Bianchi on FRW); p = -rho gives rho_Lambda and a0 constant; w != -1 gives both varying. The Bianchi identity on a general spacetime is NOT CLAIMED. | P8' (`POSTULATES.md`) |
| S10a | phantom mass (nu - 1) M = M (sqrt(1/4 + 1/y) - 1/2) >= 0 | `Phantom.phantom_point`, `Phantom.phantom_point_nonneg` | PROVED | S4 |
| S10b | spherical phantom density: d/dr[(nu - 1) M] = 4 pi r^2 rho_ph, rho_ph = rho((y nu)' - 1) + a0 y (nu - (y nu)')/(2 pi G r) | `Phantom.phantom_density`, `StaticSphere.phantom` | PROVED | S4, P3 |
| S10c | rho >= 0 implies rho_ph >= 0 (spherical) | `Phantom.nuB_gt_ynuDeriv`, `Law.ynu_deriv_gt_one`, `Phantom.phantom_density_nonneg` | PROVED; the non-spherical (disc) case is row S10c-disc | S10b |
| S10c-disc | (A1) the non-spherical field equation: (a) slab: g' = (nu g_N)' with g(0) = g_N(0) = 0 gives the law exactly at every height (G16's vertical field); (b) infinite cylinder: (R g)' = (R nu g_N)', regular on the axis, gives the law at every R != 0; (c) div[(nu - 1) g_N] = (nu - 1) div g_N + grad nu . g_N, rho_ph = (nu - 1) rho - grad nu . g_N/(4 pi G), and in vacuum rho_ph < 0 iff grad y . g_N < 0 (the disc phantom's sign condition); (d) QUMOND as an L^2 projection: g = P_K(nu g_N), <g, nu g_N> = norm(g)^2, norm(g) <= norm(nu g_N), Pythagoras with the curl part | `Disc.const_of_same_deriv`, `Disc.slab_exact`, `Disc.cylinder_exact`, `Disc.phantom_identity3`, `Disc.phantom_density3`, `Disc.phantom_negative_iff`, `Disc.qumond_projection`; uniqueness (ELV2): `ELV2.JB_strictMono`, `ELV2.weak_unique`, `ELV2.strong_is_weak_on`, `ELV2.formB_weak_unique`, `ELV2.formB_strong_unique`, `ELV2.poisson_unique`, `ELV2.stationary_unique` | **PROVED (PARTIAL: uniqueness PROVED on boxes with Dirichlet data (ELV2): form B's flux v -> mu(abs(v)/a0) v is strictly monotone, so the AQUAL / form B equation, each linear Poisson step of QUMOND, and the action's stationary points (ELV1 A1) have at most one C^1 solution with given rho and boundary values. Remaining: existence (direct method; Mathlib has no Sobolev spaces), uniqueness on all of R^3 with a condition at infinity and on non-box regions, and the identification of K with the L^2 gradient fields of R^3 (Mathlib has no Newtonian potential and no Helmholtz-Hodge decomposition of L^2(R^3)))** | S4, S14a (nu' < 0) |
| S11a | lensing = dynamics when Phi = Psi; the lensing mass is M + M_ph | `Lensing.lensing_equals_dynamics`, `Lensing.lensing_accel_is_law`, `Lensing.lensing_mass`, `StaticSphere.lensing` | PROVED | P12, S4 |
| S11b | conformal factor cancels from Phi + Psi (MUT2 erratum E1); conformal rescaling keeps the null cone | `Lensing.conformal_linear`, `Lensing.conformal_cancel`, `Lensing.null_cone_conformal` | PROVED | algebra |
| S12a | Solar System: (g - g_N)/g_N <= a0/g_N | `Solar.newton_relative` | PROVED | S5 |
| S12b | the screen: exactly Newton inside L*, the law outside | `Solar.screened_inside`, `Solar.screened_outside` | PROVED (radius form only); the covariant key is NOT FORMALIZED (why: the action lacks it, MUT2 erratum E2) | **P14 (FITTED)** |
| S12c | aether PPN: alpha1 = -4 c14; alpha2 closed form; alpha2 = 0 iff c2(1 - 2 c14) = c14; c_T = c | `Solar.alpha1_clock`, `Solar.alpha2_clock`, `Solar.alpha2_zero_locus`, `Solar.cT_clock` | PROVED from the literature formulas | P13 |
| S12d | (A1) PPN at post-Newtonian order: KM1's static equations hold iff phi = psi = 8 pi G rho/(k^2 (alpha_c - 2)) (gamma = 1, G_N = G/(1 - alpha_c/2)); KM3's O(m^2/r^2) equations with gamma = 1 force b = 0, zeta_2 = (alpha_c - 2)/8, so beta = 1 + b = 1 (control gamma = 2: beta = 3/2); BPS alpha_2 differs from the FJ closed form by alpha_c^2 (alpha_c + 3 c_2)/(2 c_2 (2 - alpha_c)); Nordtvedt eta_N; Mercury factor 1; the law sector adds 0 inside the screen and at most a0/g_N outside | `PPN.static_linear`, `PPN.newton_constant`, `PPN.beta_one`, `PPN.beta_readoff`, `PPN.beta_value`, `PPN.beta_control`, `PPN.alpha2_bps_vs_fj`, `PPN.nordtvedt`, `PPN.mercury`, `PPN.screen_ppn` | **PROVED (PARTIAL: the 1PN / 2PN static field equations enter as KM1's and KM3's polynomial forms; their derivation from the action is KM3's sympy, not Lean, because Mathlib has no Lorentzian curvature calculus; the PPN parameter formulas (Nordtvedt, Mercury) are literature, P13-type)** | P12, P13, S12a, S12b |
| S13a | a conserved current dilutes as a^-3 (cold dust, rules 2, 3) | `Cosmo.conserved_comoving`, `Background.dust` | PROVED | P9 |
| S13b | the K(Q) clock's FRW energy is dust plus an a^-6 remainder; the stiffness stress vanishes on FRW; Y-gating | `Cosmo.frw_dust_QX17B`, `Cosmo.ac2q_frw_stress_zero`, `Cosmo.Y_gating` | PROVED (algebra of QX17B, L297) | - |
| S13c | H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L; Omega_m = (1 + X) Omega_b | `Cosmo.friedmann_share`, `Cosmo.omega_m_share`, `Background.expansion` | PROVED | P9, P10, **P11 (FITTED)** |
| S13d | (A1) CMB-era perturbations: the linear fluid equations (w, c_s^2, eps) are CDM's exactly at w = c_s^2 = eps = 0; the pressure term is at most 1e-9 k^2 abs(delta) for c_s^2 <= 1e-9; the Y-gated coupling has zero linear coefficient; Poisson source rho_b (delta_b + X delta_c), i.e. omega_c = X omega_b; EdS modes t^(2/3), t^(-1) | `Perturb.cdm_reduction`, `Perturb.pressure_bound`, `Perturb.y_gating_linear`, `Perturb.gated_equations`, `Perturb.poisson_source`, `Perturb.omega_share`, `Perturb.eds_growing`, `Perturb.eds_decaying` | **PROVED (PARTIAL: the photon / neutrino Boltzmann hierarchy, recombination and the line-of-sight projection are CLASS / CAMB numerics; Mathlib has no existence theory for the infinite ODE hierarchy and no spherical Bessel functions; the fluid equations' form is literature (conformal Newtonian gauge); X itself is fitted)** | P10, **P11 (FITTED)**, S13b |
| S14a | static-law health: F' > 0 (no ghost), (x mu)' > 0 (elliptic), (y nu)' > 1 (QUMOND well-posed), nu' < 0 | `Law.F_prime_pos`, `Law.ellipticity`, `Law.ynu_hasDeriv`, `Law.ynu_deriv_gt_one`, `Law.nuB_hasDeriv`, `Law.nuB_deriv_neg` | PROVED | P1 |
| S14b | (A1) khronon / light-cone health: K(Q) = mu^2 (Q - 1)^2 has K'' = 2 mu^2 >= 0; the FRW scalar kinetic matrix (beta = 0 route, eta = 0) has no negative entry; sigma eliminated: V_ss > 0 and the effective coefficient a^3 (K K'' a^2 + 2 K N^2 k^2 + K'' gamma_L k^2)/(4 H^2 K N^3 (K a^2 + gamma_L k^2)) > 0; Minkowski tensor: kinetic 1/(16K) > 0, omega^2 = k^2; criterion B: tau advances along every future causal displacement and no chain closes; criterion A's FAILS content; G8b's chain in its one-cell (diagonal) case | `Health.KQ_taylor`, `Health.KQ2_nonneg`, `Health.kin_entries`, `Health.sigma_eliminated`, `Health.tensor_minkowski`, `Health.tau_advances`, `Health.no_closed_chain`, `Health.critA_outside_cone`, `Health.g8b_one_cell` | **PROVED (PARTIAL: G8b's multi-cell discretised chain is H2N5's own Lean file, cited, not re-proved here; its continuum hypotheses H-W, H-R, H-T remain, because Mathlib has no Sobolev spaces with boundary conditions, no closed quadratic forms and no Friedrichs extension; the Minkowski scalar sector and non-FRW backgrounds are C5's WKB numerics; NOGO2's media are not re-proved)** | P13 (the khronon sector's Lagrangian lines, C5) |
| S15 | counted once: M_tot = (1 + X) M_b; baryon fraction 1/(1 + X) = 100/641 | `Cosmo.counted_once`, `Cosmo.counted_once_value`, `FormB.hot_baryon_fraction` | PROVED from the rule | P15, **P11** |
| S16 | rule 6: v*(z) = v*(0) H0/H(z) falls with H; R_3 and the joint | `Cosmo.vstar_scaling` | v* algebra PROVED; R_3 and the joint NOT FORMALIZED (why: a lane's construction from FLD1's shells; the record shows it is not constructible in the action family) | P16 |
| S17 | the screen length L* | `FormB.Lstar` | **POSTULATE-FITTED** | P14 |

## 2. The 17 gates: which theorems each prediction rests on, and what is not Lean

Lean certifies the formula chain. The grade comes from numerics and data.

Regression tests (`drv1_regress.py` -> `drv1_regress.out`, relative tolerance 1e-12) check that the record's graders
implement the Lean-proved closed forms:
- T0-T3: the law in QX8, PD1, LAW2, ASG1, LCU1, RTG10;
- T4: the phantom mass in PD1;
- T5-T8: the footings and Z in a0kit.

A1's regressions (`drv1_a1_regress.py` -> `drv1_a1_regress.out`, ALL PASS) check GTL3's G8a sympy strings, KM3's
stored PPN rows, printed O(e^2) equations and P1/P2 strings, the FJ-BPS difference, the slab and cylinder solutions
(integrated at 30 digits, both footings) and the EdS modes against the A1 closed forms at 1e-12; CO1's
omega_d/omega_b against X is information only.

| gate | final word (can / alt) | theorems the prediction rests on | not Lean (numerics, data, grader) |
|---|---|---|---|
| G0 (G0b) one covariant action | FAILS / FAILS | S2-S4 (`flux_from_F`, `spherical_law`, `ELV1.radial_stationary_iff`, `ELV1.D3.formB_stationary3_iff`): the static law (spherical, and the 3-D field equation on boxes) comes from one action by a proved variation | Rule 6's charge from the clock's flow is NOT FORMALIZED (P16). JCL1/FLD1 numerics give 1-7 %. Spine gap. |
| G1 Cassini quadrupole | PASSES / PASSES | S12b `screened_inside` (Newton inside L*), S12a | AX1's Q2 number; L* fitted (P14) |
| G2 wide binaries | FAILS / FAILS | S12a `newton_relative`, S12b `screened_*`, S5 | CQ2/C6 solvers; Gaia data |
| G3 PPN gamma, beta; planets | PASSES / PASSES | S11a `lensing_equals_dynamics` (P12), S12a, S12c; (A1) S12d `static_linear` (gamma = 1), `beta_one` / `beta_value` (beta = 1), `screen_ppn`, `nordtvedt`, `mercury` | the PN field equations' derivation from the action (KM3 sympy; S12d residual); V3W numerics |
| G4 c_T = c | PASSES / PASSES | S12c `cT_clock` | Jacobson's formula is P13 (literature); V3W number |
| G5 lensing slip | PASSES / PASSES | S11a (slip = 0 under P12) | V3W number for the residual slip |
| G6 outer globular clusters | PASSES / PASSES | S12b, S5 | D10 numerics; L* >= 21.7 / 22.9 pc is P14's fit |
| G7 no dark-matter particle | PASSES / PASSES | structural: `FormB`, `Background` contain no particle field; the cold component enters only as X rho_b in P10 | - (definitional) |
| G8 health H1-H3 | PASSES / PASSES (criterion A FAILS beside) | S14a (static law); (A1) S14b `kin_entries`, `sigma_eliminated`, `tensor_minkowski` (G8a), `g8b_one_cell` (G8b), `tau_advances`, `no_closed_chain`, `critA_outside_cone` (G8c) | G8b's multi-cell chain (H2N5) and its continuum hypotheses; C5's Minkowski scalar / non-FRW numerics |
| G9 alpha1 = alpha2 = 0 | PASSES / PASSES | S12c `alpha1_clock`, `alpha2_zero_locus` | AX1 leaf tilt number; FJ formulas are P13 |
| G10 (G10a-d) rotation curves, RAR | FAILS / FAILS (G10c) | S4 `spherical_law`, S5, S6, S7 `btfr_limit`, S8 footings; S2b `ELV1.D3.formB_stationary3_iff` (the 3-D field equation behind the disc numerics is the action's); (A1) S10c-disc `cylinder_exact`, `qumond_projection`, `phantom_negative_iff` | 3-D disc existence; whole-space uniqueness (S10c-disc residual; box uniqueness ELV2). Graders QX8, RTG10, LAW2 (regression T0, T1 pass). SPARC, HUD, AGC 114905 data. |
| G11 (G11a) galaxy-galaxy lensing | FAILS / FAILS | S11a `lensing_mass`, S10a `phantom_point` (PD1 regression T4), S15; (A1) S10c-disc `phantom_density3` | Rule 6 layout (P16) NOT FORMALIZED; KiDS data; FBR1 grader |
| G12 DR4 Milky Way curve | PASSES / PASSES | S4-S8; (A1) S10c-disc `qumond_projection` | Non-spherical MW model (S10c-disc residual); DR4 data; LFL1 |
| G13 (G13a) outer cluster shear | FAILS / FAILS | S11a `lensing_mass`, S11b `conformal_cancel` (MUT2 erratum), S15 `counted_once` | ZN4/RTG13 shear model; cluster data |
| G14 CMB era | PASSES / PASSES (by construction) | S13a `conserved_comoving`, S13c `friedmann_share`, `Background.expansion`; (A1) S13d `cdm_reduction`, `pressure_bound`, `y_gating_linear`, `poisson_source`, `omega_share`, `eds_growing` | X fitted to the CMB (P11); Boltzmann numerics (S13d residual) |
| G15 registered DR4 wide-binary label | CANNOT BE DECIDED WITH DATA IN HAND | as G2 | DR4 data; sigma_b |
| G16 MW vertical field, pulsar accelerations | NOT DECIDED (by Carl's decision 12-07n) | S4-S8 (law, footings); (A1) S10c-disc `slab_exact` (the vertical field near a disc is the law exactly, under the slab's symmetry) | Finite-disc corrections to the slab (S10c-disc residual); RKZ/PSR1 numerics; pulsar data |

**Gaps that keep the spine PARTIAL:**
- (i) S2b: the Euler-Lagrange variation. CLOSED in spherical symmetry (ELV1) and in 3-D on boxes away from field
  nulls (ELV1 A1). Residual: general domains; points where grad phi = 0.
- (ii) The non-spherical field equation: G10, G11, G12, G16 use it. DERIVED from the action (ELV1 A1: boxes,
  grad phi != 0), so its variational part is closed. Its solution for discs: after DRV1 A1, PROVED (PARTIAL) for the
  slab, the cylinder and the projection form; uniqueness is PROVED on boxes with Dirichlet data (ELV2: strict
  monotonicity of the flux); the residual is 3-D existence for a general disc, uniqueness on all of R^3 with a
  condition at infinity, the QUMOND Poisson solve and the Helmholtz identification (S10c-disc), which the record
  does numerically.
- (iii) S9: the Bianchi tensor step. CLOSED on flat FRW (ELV1): the Christoffel symbols, the covariant divergence and
  the contracted Bianchi identity are all computed from the metric. The general-spacetime identity is not claimed.
- (iv) S12d: PPN gamma and beta at post-Newtonian order. After A1: PROVED (PARTIAL); residual = deriving the PN
  field equations from the action.
- (v) S13d: the CMB perturbations. After A1: PROVED (PARTIAL); residual = the Boltzmann hierarchy, recombination,
  line of sight, and X's fit.
- (vi) S14b: the khronon / light-cone health. After A1: PROVED (PARTIAL); residual = G8b's multi-cell chain (cited
  from H2N5) and its continuum hypotheses, the Minkowski scalar sector and non-FRW backgrounds.
- (vii) S16: rule 6, R_3 and the joint.
- (viii) S12b: the screen's covariant key.

(i) and (iii) are proved in their spherical / FRW scope (ELV1). The literature formulas in P12 and P13 remain. (ii), (iv),
(v) and (vi) were real analysis the record did numerically; A1 proved their algebraic and one-dimensional content and
named each residual, which is again a Mathlib gap (PDE on R^3, Lorentzian curvature, infinite ODE hierarchies,
unbounded operators) or the record's numerics. (vii) and (viii) are not derivable on the record.
