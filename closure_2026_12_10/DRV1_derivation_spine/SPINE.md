# DRV1 — the derivation spine of form B, step by step

Lane DRV1, 2026-12-10. Lean modules: `fable_independent_2026/lean_2026/DRV1/` (Law, Field, Scale, Phantom, Lensing,
Solar, Cosmo, Spine). Library `DRV1`; `lake build DRV1` passes. Postulate names follow `POSTULATES.md`.

Naming: `Module.name` (Law, Field, Scale, Phantom, Lensing, Solar, Cosmo) is the Lean constant `DRV1.name`;
`FormB.x`, `StaticSphere.x` and `Background.x` are `DRV1.FormB.x` and so on.

Status words:
- PROVED: a Lean theorem from the postulates named.
- POSTULATE / POSTULATE-FITTED: a named premise.
- NOT FORMALIZED (why): a step the chain needs that Lean does not check.

Every theorem below depends only on `propext`, `Classical.choice`, `Quot.sound` (`drv1_axioms.out`).

## 1. The steps

| step | statement | Lean theorem(s) | status | rests on |
|---|---|---|---|---|
| S1 | the postulate set is consistent | `FormB.consistent`, `StaticSphere.pointMass`, `Background.exists_bg` | PROVED | - |
| S2a | the radial density (a0^2/8 pi G) F(g^2/a0^2) has g-derivative mu(g/a0) g / (4 pi G) | `Law.flux_from_F` | PROVED | P1 |
| S2b | the field equation d/dr[r^2 mu g] = 4 pi G r^2 rho is the action's Euler-Lagrange equation | `StaticSphere.EL` (field) | POSTULATE (P2); NOT FORMALIZED (why: Mathlib has no variational calculus for fields) | P1 |
| S2c | spherical Gauss step: mu(g/a0) g = g_N at every r > 0 | `Field.gauss_flux_deriv`, `Field.gauss_form` | PROVED | P2, P3, P4 |
| S3 | F'(x^2) = mu(x) = x/(1 + x) | `Law.F_hasDeriv`, `Law.muB_eq_Fprime` | PROVED | P1 |
| S4 | mu(g/a0) g = g_N iff g = nu(g_N/a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), iff g^2/(a0+g) = g_N | `Law.muB_inv_iff`, `Law.nuB_root`, `Law.law_iff_nu`, `Law.gauss_iff_law`, `Field.spherical_law`, `Field.spherical_law_rule4`, `StaticSphere.law`, `StaticSphere.law_rule4` | PROVED: **nu is DERIVED from the action in spherical symmetry**; the action's F is postulated | P1-P4 |
| S5 | Newtonian limit: 1 <= nu(y) <= 1 + 1/y, nu -> 1; 0 <= g - g_N <= a0 | `Law.nuB_ge_one`, `Law.nuB_newton_bound`, `Law.nuB_newton`, `Law.newton_excess`, `StaticSphere.newton_limit` | PROVED | S4 |
| S6 | deep limit: nu(y) sqrt y = sqrt y/2 + sqrt(y/4 + 1) -> 1; g = [nu sqrt y] sqrt(g_N a0) | `Law.nuB_mul_sqrt`, `Law.nuB_deep`, `Law.deep_form`, `StaticSphere.deep` | PROVED | S4 |
| S7 | BTFR: (r g)^2 -> G M a0 for a point mass, on either footing | `Scale.btfr`, `Scale.btfr_tied`, `FormB.btfr_limit` | PROVED | S6, P5-P7 |
| S8a | units fix the tie's exponents (1, 1/2, 1/2) | `Scale.dim_unique` | PROVED | P5 (monomial premise) |
| S8b | ALT: a0 = kappa c sqrt(G rho_crit) = c H0 / (2 sqrt(8 pi/3)), with 5.7888 < 2 sqrt(8 pi/3) < 5.7889 | `Scale.a0_alt_general`, `Scale.a0_alt_footing`, `Scale.Zfoot_eq`, `Scale.Z_bounds`, `FormB.a0_alt_value` | PROVED | P5, **P6 (FITTED)**, P7 alt |
| S8c | CANONICAL: a0 = sqrt(Omega_L) c H0 / (2 sqrt(8 pi/3)); ratio to alt = sqrt(Omega_L) for any kappa > 0 | `Scale.a0_canonical_general`, `Scale.a0_canonical_footing`, `Scale.footing_ratio`, `FormB.a0_canonical_value`, `FormB.footings_ratio` | PROVED | P5, **P6 (FITTED)**, P7 canonical |
| S8d | Lambda form: a0 = c^2 sqrt(Lambda / 32 pi) | `Scale.a0_lambda_form`, `FormB.a0_lambda_value` | PROVED | P5, P6 |
| S8e | kappa is a0 / (c sqrt(G rho)): nothing fixes its value | `Scale.kappa_of_a0` | PROVED (a statement that kappa is free) | P5 |
| S9 | a0 constant (AZT1) | `Scale.rho_const_of_bianchi`, `Scale.a0_const`; in `FormB` a0 is a coefficient | PROVED from P8; the Bianchi tensor step is NOT FORMALIZED (why: no covariant-divergence calculus) | P8 |
| S10a | phantom mass (nu - 1) M = M (sqrt(1/4 + 1/y) - 1/2) >= 0 | `Phantom.phantom_point`, `Phantom.phantom_point_nonneg` | PROVED | S4 |
| S10b | spherical phantom density: d/dr[(nu - 1) M] = 4 pi r^2 rho_ph, rho_ph = rho((y nu)' - 1) + a0 y (nu - (y nu)')/(2 pi G r) | `Phantom.phantom_density`, `StaticSphere.phantom` | PROVED | S4, P3 |
| S10c | rho >= 0 implies rho_ph >= 0 (spherical) | `Phantom.nuB_gt_ynuDeriv`, `Law.ynu_deriv_gt_one`, `Phantom.phantom_density_nonneg` | PROVED; the non-spherical (disc) phantom is NOT FORMALIZED (why: needs the 3-D QUMOND Poisson problem; it can be negative there) | S10b |
| S11a | lensing = dynamics when Phi = Psi; the lensing mass is M + M_ph | `Lensing.lensing_equals_dynamics`, `Lensing.lensing_accel_is_law`, `Lensing.lensing_mass`, `StaticSphere.lensing` | PROVED | P12, S4 |
| S11b | conformal factor cancels from Phi + Psi (MUT2 erratum E1); conformal rescaling keeps the null cone | `Lensing.conformal_linear`, `Lensing.conformal_cancel`, `Lensing.null_cone_conformal` | PROVED | algebra |
| S12a | Solar System: (g - g_N)/g_N <= a0/g_N | `Solar.newton_relative` | PROVED | S5 |
| S12b | the screen: exactly Newton inside L*, the law outside | `Solar.screened_inside`, `Solar.screened_outside` | PROVED (radius form only); the covariant key is NOT FORMALIZED (why: the action lacks it, MUT2 erratum E2) | **P14 (FITTED)** |
| S12c | aether PPN: alpha1 = -4 c14; alpha2 closed form; alpha2 = 0 iff c2(1 - 2 c14) = c14; c_T = c | `Solar.alpha1_clock`, `Solar.alpha2_clock`, `Solar.alpha2_zero_locus`, `Solar.cT_clock` | PROVED from the literature formulas | P13 |
| S12d | PPN gamma = beta = 1 at the post-Newtonian order of the full action | - | NOT FORMALIZED (why: needs the PN expansion of the aether + scalar action; G3's number is V3W's numerics) | P12, P13 |
| S13a | a conserved current dilutes as a^-3 (cold dust, rules 2, 3) | `Cosmo.conserved_comoving`, `Background.dust` | PROVED | P9 |
| S13b | the K(Q) clock's FRW energy is dust plus an a^-6 remainder; the stiffness stress vanishes on FRW; Y-gating | `Cosmo.frw_dust_QX17B`, `Cosmo.ac2q_frw_stress_zero`, `Cosmo.Y_gating` | PROVED (algebra of QX17B, L297) | - |
| S13c | H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L; Omega_m = (1 + X) Omega_b | `Cosmo.friedmann_share`, `Cosmo.omega_m_share`, `Background.expansion` | PROVED | P9, P10, **P11 (FITTED)** |
| S13d | CMB spectra (perturbations, Boltzmann hierarchy) | - | NOT FORMALIZED (why: CJ1's Boltzmann numerics) | P10, P11 |
| S14a | static-law health: F' > 0 (no ghost), (x mu)' > 0 (elliptic), (y nu)' > 1 (QUMOND well-posed), nu' < 0 | `Law.F_prime_pos`, `Law.ellipticity`, `Law.ynu_hasDeriv`, `Law.ynu_deriv_gt_one`, `Law.nuB_hasDeriv`, `Law.nuB_deriv_neg` | PROVED | P1 |
| S14b | khronon / light-cone health (G8's H1-H3, criteria A and B) and NOGO2's no-ghost / no-growth media | - | NOT FORMALIZED in DRV1 (why: H2N3/H2N5 and NOGO2 certify other sectors and candidate screens with their own Lean files; they were not re-proved on this spine) | - |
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

| gate | final word (can / alt) | theorems the prediction rests on | not Lean (numerics, data, grader) |
|---|---|---|---|
| G0 (G0b) one covariant action | FAILS / FAILS | S2-S4 (`flux_from_F`, `spherical_law`): the static law comes from one action | Rule 6's charge from the clock's flow is NOT FORMALIZED (P16). JCL1/FLD1 numerics give 1-7 %. Spine gap. |
| G1 Cassini quadrupole | PASSES / PASSES | S12b `screened_inside` (Newton inside L*), S12a | AX1's Q2 number; L* fitted (P14) |
| G2 wide binaries | FAILS / FAILS | S12a `newton_relative`, S12b `screened_*`, S5 | CQ2/C6 solvers; Gaia data |
| G3 PPN gamma, beta; planets | PASSES / PASSES | S11a `lensing_equals_dynamics` (P12), S12a, S12c | gamma, beta at PN order NOT FORMALIZED (S12d); V3W numerics |
| G4 c_T = c | PASSES / PASSES | S12c `cT_clock` | Jacobson's formula is P13 (literature); V3W number |
| G5 lensing slip | PASSES / PASSES | S11a (slip = 0 under P12) | V3W number for the residual slip |
| G6 outer globular clusters | PASSES / PASSES | S12b, S5 | D10 numerics; L* >= 21.7 / 22.9 pc is P14's fit |
| G7 no dark-matter particle | PASSES / PASSES | structural: `FormB`, `Background` contain no particle field; the cold component enters only as X rho_b in P10 | - (definitional) |
| G8 health H1-H3 | PASSES / PASSES (criterion A FAILS beside) | S14a (static law) | Khronon / light-cone health NOT FORMALIZED here (S14b); H2N3, H2N5 |
| G9 alpha1 = alpha2 = 0 | PASSES / PASSES | S12c `alpha1_clock`, `alpha2_zero_locus` | AX1 leaf tilt number; FJ formulas are P13 |
| G10 (G10a-d) rotation curves, RAR | FAILS / FAILS (G10c) | S4 `spherical_law`, S5, S6, S7 `btfr_limit`, S8 footings | Disc (non-spherical) field equation NOT FORMALIZED. Graders QX8, RTG10, LAW2 (regression T0, T1 pass). SPARC, HUD, AGC 114905 data. |
| G11 (G11a) galaxy-galaxy lensing | FAILS / FAILS | S11a `lensing_mass`, S10a `phantom_point` (PD1 regression T4), S15 | Rule 6 layout (P16) NOT FORMALIZED; KiDS data; FBR1 grader |
| G12 DR4 Milky Way curve | PASSES / PASSES | S4-S8 | Non-spherical MW model; DR4 data; LFL1 |
| G13 (G13a) outer cluster shear | FAILS / FAILS | S11a `lensing_mass`, S11b `conformal_cancel` (MUT2 erratum), S15 `counted_once` | ZN4/RTG13 shear model; cluster data |
| G14 CMB era | PASSES / PASSES (by construction) | S13a `conserved_comoving`, S13c `friedmann_share`, `Background.expansion` | X fitted to the CMB (P11); Boltzmann numerics (S13d) |
| G15 registered DR4 wide-binary label | CANNOT BE DECIDED WITH DATA IN HAND | as G2 | DR4 data; sigma_b |
| G16 MW vertical field, pulsar accelerations | NOT DECIDED (by Carl's decision 12-07n) | S4-S8 (law, footings) | Non-spherical field; RKZ/PSR1 numerics; pulsar data |

**Gaps that keep the spine PARTIAL:**
- (i) S2b: the Euler-Lagrange variation.
- (ii) The non-spherical field equation: G10, G11, G12, G16 use it.
- (iii) S9: the Bianchi tensor step.
- (iv) S12d: PPN gamma and beta at post-Newtonian order.
- (v) S13d: the CMB perturbations.
- (vi) S14b: the khronon / light-cone health.
- (vii) S16: rule 6, R_3 and the joint.
- (viii) S12b: the screen's covariant key.

(i), (iii) and the literature formulas in P12 and P13 are standard results that Mathlib cannot yet state. (ii), (iv),
(v) and (vi) are real analysis the record does numerically. (vii) and (viii) are not derivable on the record.
