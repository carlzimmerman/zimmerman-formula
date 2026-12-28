# DRV1 — the derivation spine of form B, step by step

Lane DRV1, 2026-12-10. Lean modules: `fable_independent_2026/lean_2026/DRV1/` (Law, Field, Scale, Phantom, Lensing,
Solar, Cosmo, Spine; addendum A1: Health, PPN, Disc, Perturb; addendum A2: PNDerive, Scalar, G8bChain, Rules,
Hierarchy). Library `DRV1`; `lake build DRV1` passes. Postulate
names follow `POSTULATES.md`.

Addendum A1 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A1.md`, origin eb88293e48) formalized the four
steps the record did numerically: S10c-disc, S12d, S13d, S14b. Each is now **PROVED (PARTIAL)** with its exact
residual named in its row.

Addendum A2 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A2.md`, origin fedeb9a3b6) drove the spine
toward SPINE COMPLETE: S12d's PN field equations derived from the static density, S14b's Minkowski scalar sector and
G8b's chain on the spine, S12b and S16 as exact postulates P14 and P16 with every consequence proved, S13d's cold
hierarchy, S9's scope stated; ELV1 patch 3 applied to S2b. **Final word: SPINE PARTIAL**; the five PROVED (PARTIAL)
rows S2b, S10c-disc, S12d, S13d, S14b block SPINE COMPLETE, each on a named Mathlib gap or compiled numerics.

PNX1 patch (lane PNX1, `../PNX1_pn_from_action/PNX1_SPINE_PATCH.md`), applied here: rows S12c, S12d, gap (iv),
the G3 / G9 link columns and P13. Words and counts are unchanged; residuals narrow. The PNX1 theorems are in the separate
Lean library `PNX1` (`../PNX1_pn_from_action/pnx1_axioms.out`: 12/12 standard).

Addendum A9 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A9.md`, origin caee3c3eb9; amendment R3n2,
origin 9f5ddf2f0c) is the closure pass: one word per row (final table at the end of this file). **SPINE CLOSED: NO;
SPINE COMPLETE: NO**: 26 PROVED, 2 POSTULATE, 1 FITTED, 5 OPEN (S2b, S10c-disc, S12d, S13d, S14b), each OPEN row
with its residual named. Module `DRV1/Closure.lean` (namespace `DRV1.CL`): the radial lattice equals the continuum
law exactly at its faces.

Addendum A8 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A8.md`, origin 2d47089dd5) attacked AQUAL
existence by the direct method, discrete first (`DRV1/Lattice.lean`). **DISCRETE AQUAL PROVED**: form B's lattice
functional sum_k w_k F(|G_k u + g_k|^2) + <c, u> has exactly one minimiser under the discrete Dirichlet Poincare
condition (`LAT.formB_lattice_existsUnique`), and it satisfies the two-point-flux EL equations
(`LAT.formB_lattice_EL`). The continuum residual is named exactly: H^1 spaces with Dirichlet traces, the Poincare
inequality, weak lower semicontinuity, Rellich compactness, and lattice-to-continuum convergence (none in Mathlib).
S10c-disc stays PROVED (PARTIAL); counts unchanged; **SPINE PARTIAL**. Solvers: HLZ1's no_transverse mode solves
exactly this lattice's EL; the record's production AQUAL solvers (QX4 / QX8, PSR1, HLZ1 default) put an interpolated
transverse gradient into mu and are not the critical point of a lattice energy.

Addendum A7 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A7.md`, origin 3ae5a8e435) asked which static
functional form B has. **The record's adopted action is AQUAL**: rule 1 names QX17's action (A) (v3s), whose static
weak limit is div[mu(|grad Phi|/a0) grad Phi] + mu_K^2 Phi = 4 pi G rho_b (QX17; RTS1 [R28]); SFR1 calls form B's
carrier "v3s, not C5". QUMOND is TWA1's candidate C5, never adopted; only ASG1's carrier label conflates the two. P1
was not mis-transcribed and is unchanged. Module `DRV1/BiPotential.lean` (namespace `DRV1.BP`) derives Milgrom's
bi-potential action's EL system in 3-D with ELV1's machinery: exactly QUMOND's two Poisson equations
(`BP.bipotential_EL`; with the record's Q' = nu(sqrt z), `BP.qumond_EL` on regions where grad psi has no null), and
the law in spherical symmetry (`BP.spherical_qumond_law`). That is a CARRIER-ALTERNATIVE result (C5's static limit
derived; with A3 + A6 its solution exists weakly), not a spine row. S10c-disc stays PROVED (PARTIAL): its residual
is AQUAL 3-D existence (monotone operator / direct method). Counts unchanged; **SPINE PARTIAL**.

Addendum A6 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A6.md`, origin 1b9d8744f6) closed QUMOND's
second solve in the weak sense for QUMOND's own field (`Assemble.qumond_weak_solve`). S10c-disc stays PROVED
(PARTIAL): the action's own 3-D equation is AQUAL's (S2b), whose existence is open; counts unchanged;
**SPINE PARTIAL** (not COMPLETE apart from P14 / P16 and the CMB numerics boundary).

Addendum A5 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A5.md`, origin 3960557cbb) showed that a
classical C^2 second solve cannot exist (a NO-GO at the null of g_N) and closed the weak second solve for every
continuous W = O(abs(x)^-3). The link to QUMOND's own W (a smooth monopole) is not formalized, so S10c-disc stays
PROVED (PARTIAL); counts unchanged; **SPINE PARTIAL**.

Addendum A4 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A4.md`, origin d68da9d1c2) split QUMOND's
second solve into an exact monopole (closed-form, log-growing potential) and a remainder that decays like abs(x)^-3,
with no Riesz transforms. The remainder's potential is not yet constructed, so S10c-disc stays PROVED (PARTIAL);
counts unchanged; **SPINE PARTIAL**.

Addendum A3 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A3.md`, origin 562d0d9347) proved QUMOND's
first solve on R^3 (the Newtonian potential: C^2, Poisson's equation everywhere, decay, uniqueness among decaying
solutions) and the phantom source's continuity and bounds. S10c-disc stays PROVED (PARTIAL) with its residual
narrowed to the second solve; counts unchanged; **SPINE PARTIAL**.

ELV2 patch (lane ELV2, `../ELV2_3d_uniqueness/ELV2_SPINE_PATCH.md`), applied here: row S10c-disc cites the separate
Lean library `ELV2` for uniqueness on boxes (Dirichlet data); its word and the counts are unchanged, its residual
narrows. `../ELV2_3d_uniqueness/elv2_axioms.out` shows every ELV2 theorem clean.

ELV1 patches (lane ELV1; patch 1 origin 1bdff3083a, `ELV1_SPINE_PATCH.md`; patch 2 origin 8b769849bc,
`ELV1_SPINE_PATCH_2.md`, the 3-D variation on boxes), applied here: S2b and S9 now cite theorems of
the separate Lean library `ELV1` (which imports DRV1's Law, Field, Scale and Spine unchanged). They are referenced
by name (`ELV1.x`, `ELV1.FRW.x`), not copied; `drv1_elv1_axioms.out` (from `DRV1_ELV1_Axioms.lean`, which imports
both libraries) shows every cited constant clean.

Naming: `Module.name` (Law, Field, Scale, Phantom, Lensing, Solar, Cosmo, Health, PPN, Disc, Perturb, PNDerive,
Scalar, Hierarchy, Newton, Split, Solve2, Assemble; `BP.x` is `DRV1.BP.x`; `LAT.x` is `DRV1.LAT.x`; `CL.x` is `DRV1.CL.x`) is the Lean constant `DRV1.name`; `G8b.x` is `DRV1.G8b.x`; `P14Screen.x`, `P16Joint.x` are
`DRV1.P14Screen.x`, `DRV1.P16Joint.x`;
`FormB.x`, `StaticSphere.x` and `Background.x` are `DRV1.FormB.x` and so on.

Status words:
- PROVED: a Lean theorem from the postulates named.
- PROVED (PARTIAL: residual): Lean theorems for the step's content, with the named residual taken as hypotheses or
  left to the record's numerics.
- POSTULATE / POSTULATE-FITTED: a named premise.
- NOT FORMALIZED (why): a step the chain needs that Lean does not check.
- COMPLETE-WITH-NUMERICS (A2, defined in `FROZEN_CRITERIA_A2.md` section 2 before grading): the numerical integration
  of PROVED equations, with a regression showing the code integrates exactly those equations. No row has it.
- POSTULATE (physics not derived by the action) (A2): S12b (P14) and S16 (P16), stated as exact Lean structures.

Every theorem below depends only on `propext`, `Classical.choice`, `Quot.sound` (`drv1_axioms.out`).

## 1. The steps

| step | statement | Lean theorem(s) | status | rests on |
|---|---|---|---|---|
| S1 | the postulate set is consistent | `FormB.consistent`, `StaticSphere.pointMass`, `Background.exists_bg` | PROVED | - |
| S2a | the radial density (a0^2/8 pi G) F(g^2/a0^2) has g-derivative mu(g/a0) g / (4 pi G) | `Law.flux_from_F` | PROVED | P1 |
| S2b | the field equation is the action's Euler-Lagrange equation (spherical: d/dr[r^2 mu g] = 4 pi G r^2 rho; 3-D: div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho) | spherical: `ELV1.first_variation`, `ELV1.first_variation_EL`, `ELV1.fundamental_lemma`, `ELV1.stationary_iff_EL`, `ELV1.Lrad_hasDeriv`, `ELV1.radial_stationary_iff`, `ELV1.EL_of_stationary`; 3-D: `ELV1.D3.stationaryU_iff`, `ELV1.D3.formB_stationaryU_iff` (any bounded open U), `ELV1.D3.formB_stationary3_iff_all` (box), `ELV1.D3.formB_weakU_iff` (weak form), earlier `ELV1.D3.first_variation3`, `ELV1.D3.fundamental_lemma3`, `ELV1.D3.formB_stationary3_iff`, `ELV1.D3.flux_eq`; nulls: `ELV1.D3.Jv_contDiff`, `ELV1.D3.null_forces_vacuumU`; link: `ELV1.D3.spherical_consistency` (was the field `StaticSphere.EL`) | **PROVED (PARTIAL: phi assumed C^2 on all of R^3 (C^1 for the weak form); bounded open U only; existence not addressed)** (ELV1 patches 1-3). On any bounded open U in R^3, form B's static functional is stationary iff div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho at every point of U, field nulls included (phi C^2, rho continuous on closure U); for phi only C^1 (a cored centre) the weak form holds; a C^2 solution has no field null where rho > 0. Spherical: the radial action is stationary on [a, b] iff DRV1's P-EL holds. mu = F'(x^2) = x/(1 + x). (A25: this cell is the text of the ELV1 patches. A9's word for the row is now PROVED on all of space, existence, uniqueness and a C^1 potential included; scope and limits in the final table) | P1 |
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
| S9 | a0 constant (AZT1) | `Scale.rho_const_of_bianchi`, `Scale.a0_const`; in `FormB` a0 is a coefficient; on flat FRW: `ELV1.FRW.christoffel`, `ELV1.FRW.conservation_iff`, `ELV1.FRW.lambda_rho_const`, `ELV1.FRW.lambda_a0_const`; Bianchi: `ELV1.FRW.ricci`, `ELV1.FRW.einstein`, `ELV1.FRW.bianchi_frw`, `ELV1.FRW.conservation_of_einstein`, `ELV1.FRW.lambda_const_of_einstein`, `ELV1.FRW.a0_const_of_einstein`; converse: `ELV1.FRW.rho_varies`, `ELV1.FRW.a0_varies` | **PROVED (FRW scope, which is the whole of the step's use; ELV1)**: Christoffel symbols from the metric; nabla_mu T^{mu nu} = 0 iff rho' + 3H(rho + p) = 0; nabla_mu G^{mu nu} = 0 (contracted Bianchi on FRW); p = -rho gives rho_Lambda and a0 constant; w != -1 gives both varying. (A2) a0 is defined from rho_Lambda (or rho_crit) of the FRW background and enters only there (S8, S9, S13), so the FRW identity is all the spine uses. The general-spacetime Bianchi identity is NOT CLAIMED: Mathlib has no Levi-Civita connection or Riemann tensor of a general metric. | P8' (`POSTULATES.md`) |
| S10a | phantom mass (nu - 1) M = M (sqrt(1/4 + 1/y) - 1/2) >= 0 | `Phantom.phantom_point`, `Phantom.phantom_point_nonneg` | PROVED | S4 |
| S10b | spherical phantom density: d/dr[(nu - 1) M] = 4 pi r^2 rho_ph, rho_ph = rho((y nu)' - 1) + a0 y (nu - (y nu)')/(2 pi G r) | `Phantom.phantom_density`, `StaticSphere.phantom` | PROVED | S4, P3 |
| S10c | rho >= 0 implies rho_ph >= 0 (spherical) | `Phantom.nuB_gt_ynuDeriv`, `Law.ynu_deriv_gt_one`, `Phantom.phantom_density_nonneg` | PROVED; the non-spherical (disc) case is row S10c-disc | S10b |
| S10c-disc | (A1) the non-spherical field equation: (a) slab: g' = (nu g_N)' with g(0) = g_N(0) = 0 gives the law exactly at every height (G16's vertical field); (b) infinite cylinder: (R g)' = (R nu g_N)', regular on the axis, gives the law at every R != 0; (c) div[(nu - 1) g_N] = (nu - 1) div g_N + grad nu . g_N, rho_ph = (nu - 1) rho - grad nu . g_N/(4 pi G), and in vacuum rho_ph < 0 iff grad y . g_N < 0 (the disc phantom's sign condition); (d) QUMOND as an L^2 projection: g = P_K(nu g_N), <g, nu g_N> = norm(g)^2, norm(g) <= norm(nu g_N), Pythagoras with the curl part | `Disc.const_of_same_deriv`, `Disc.slab_exact`, `Disc.cylinder_exact`, `Disc.phantom_identity3`, `Disc.phantom_density3`, `Disc.phantom_negative_iff`, `Disc.qumond_projection`; uniqueness (ELV2): `ELV2.JB_strictMono`, `ELV2.weak_unique`, `ELV2.strong_is_weak_on`, `ELV2.formB_weak_unique`, `ELV2.formB_strong_unique`, `ELV2.poisson_unique`, `ELV2.stationary_unique`; (A3) Newtonian potential on R^3: `Newton.kernel_locInt`, `Newton.newtonPot_contDiff`, `Newton.lap_convK`, `Newton.lap_kEps`, `Newton.mass_source`, `Newton.approx_identity`, `Newton.ibp_kEps`, `Newton.remove_reg`, `Newton.kernel_lap_identity`, `Newton.newton_poisson`, `Newton.harmonic_decay_zero`, `Newton.newtonPot_decay`, `Newton.poisson_unique_decaying`, `Newton.phantomV_continuous`, `Newton.phantomV_bound`, `Newton.phantomV_far`; (A4) monopole split: `Split.monopole_gradient`, `Split.Phi0_log_growth`, `Split.phantomV_lip`, `Split.gN_multipole`, `Split.phantom_remainder_decay`, `Split.growth_class_unique`; (A5) weak second solve: `Solve2.null_no_go`, `Solve2.phiW_integrable`, `Solve2.grad_kernel_identity`, `Solve2.phiW_weak`, `Solve2.newtonPot_zero_monopole`, `Solve2.gN_ne_zero_far`; (A6) QUMOND assembly: `Assemble.gN_continuous`, `Assemble.qumond_field_continuous`, `Assemble.Wr_continuous`, `Assemble.Wr_decay`, `Assemble.PhiS_contDiff`, `Assemble.PhiS_weak`, `Assemble.qumond_weak_solve` | **PROVED (PARTIAL: (A3) QUMOND's first solve is PROVED on all of R^3: for rho C^2 with compact support the Newtonian potential u = -G (1/abs(x)) * rho is C^2, satisfies Lap u = 4 pi G rho at every point, tends to 0 at infinity, and is the unique C^2 decaying solution (weak maximum principle). Uniqueness on boxes with Dirichlet data PROVED (ELV2). The phantom source field V = nu(abs(g_N)/a0) g_N is continuous on R^3 with abs(V) <= abs(g_N) + sqrt(a0 abs(g_N)) and abs(V) = O(1/r) far out (A3). (A4) Monopole split of the second solve: V(g_pm) = -grad Phi0(abs(x)) exactly, with Phi0 in closed form (arsinh) and log growth sqrt(a0 G M) log r; for rho continuous with compact support and centre of mass 0, abs(g_N - g_pm) = O(abs(x)^-4) and the remainder W = V(g_N) - V(g_pm) = O(abs(x)^-3); uniqueness in the growth class. (A5) A classical C^2 second solve does not exist (NO-GO at a null of g_N, where V ~ sqrt(a0 abs(x - x0))); in the weak sense it is CLOSED for every continuous W = O(abs(x)^-3): Phi_W(x) = (1/4 pi) integral W(y).(x - y)/abs(x - y)^3 dy converges absolutely and satisfies integral Phi_W lap psi = -integral W . grad psi; nulls of g_N lie in a bounded ball; a zero-mass source's potential decays faster than 1/r. (A6) QUMOND CLOSED (weak): g_N and V(g_N) are continuous on R^3 (nulls included); with the uniform-ball monopole the remainder is continuous and O((1 + abs(x))^-3), the monopole potential is C^1, and P = Phi_W' - Phi_s solves lap P = div V(g_N) weakly for every continuous rho with compact support (centre of mass 0). Remaining: the action's own 3-D equation is AQUAL's div(mu grad phi) = 4 pi G rho (S2b), not QUMOND's; its 3-D existence (direct method; no Sobolev spaces in Mathlib) is open; densities without compact support (an exponential disc))** (A24: this cell is A1 to A6's text; A9's word for the row is now PROVED, with its scope and limits in the final table) | S4, S14a (nu' < 0) |
| S11a | lensing = dynamics when Phi = Psi; the lensing mass is M + M_ph | `Lensing.lensing_equals_dynamics`, `Lensing.lensing_accel_is_law`, `Lensing.lensing_mass`, `StaticSphere.lensing` | PROVED | P12, S4 |
| S11b | conformal factor cancels from Phi + Psi (MUT2 erratum E1); conformal rescaling keeps the null cone | `Lensing.conformal_linear`, `Lensing.conformal_cancel`, `Lensing.null_cone_conformal` | PROVED | algebra |
| S12a | Solar System: (g - g_N)/g_N <= a0/g_N | `Solar.newton_relative` | PROVED | S5 |
| S12b | the screen: exactly Newton inside L*, the law outside | `Solar.screened_inside`, `Solar.screened_outside`; (A2) `P14Screen` (structure), `P14Screen.newton_inside`, `P14Screen.law_outside`, `P14Screen.excess_outside`, `P14Screen.jump` | **POSTULATE (P14, physics not derived by the action; MUT2 erratum E2)**, stated exactly as the Lean structure `P14Screen` (L* > 0, key r < L*, radius form); its consequences are PROVED: g = g_N inside (G1, G2 inside, G15), the law outside (G6), 0 <= g - g_N <= a0 outside, and the step (nu - 1) g_N > 0 at L* | **P14 (FITTED)** |
| S12c | aether PPN: alpha1 = -4 c14; alpha2 closed form; alpha2 = 0 iff c2(1 - 2 c14) = c14; c_T = c; (PNX1) alpha1 = -4 c14 and alpha2 = alpha2closed are DERIVED for the khronon (sympy, moving source, Foster-Jacobson and GR controls; K_B drops out); KM3's BPS form differs at second order; at form B's constants (c14 = c2 = 0, screened) alpha1 = alpha2 = 0 directly, where the FJ / closed / BPS denominators vanish | `Solar.alpha1_clock`, `Solar.alpha2_clock`, `Solar.alpha2_zero_locus`, `Solar.cT_clock`; (PNX1) `PNX1.khronon_alpha2_eq_closed`, `PNX1.khronon_vs_km3`, `PNX1.fj_undefined_at_action`, `PNX1.derived_zero_at_c14_zero` | PROVED (alpha1, alpha2 now derived by PNX1's sympy for the khronon; c_T from the literature formula) | P13 (c_T only) |
| S12d | (A1) PPN at post-Newtonian order: KM1's static equations hold iff phi = psi = 8 pi G rho/(k^2 (alpha_c - 2)) (gamma = 1, G_N = G/(1 - alpha_c/2)); KM3's O(m^2/r^2) equations with gamma = 1 force b = 0, zeta_2 = (alpha_c - 2)/8, so beta = 1; BPS alpha_2 vs FJ; Nordtvedt; Mercury; screen. (A2) the PN field equations DERIVED from the static density: K_ij = 0 on static slices; Christoffel symbols of e^(2 zeta) delta from the metric; R3 = -e^(-2 zeta)(4 lap zeta + 2 abs(grad zeta)^2); a.a = e^(-2 zeta) abs(grad n)^2; N sqrt(gamma)(R3 + alpha_c a^2) = KM3's density; radial jets; integration by parts to the first-order L1; its Euler-Lagrange expressions computed in Lean; on KM3's ansatz no O(1), O(e) term and O(e^2) = (m^2/r^2) eqN, eqZ, so `beta_one` rests on derived equations; the linear (KM1) static system from the same density (PNX1) the PN field equations of form B's own covariant action (A) (QX17 RESULT.md:21), varied by sympy from sqrt(-g) R with the full 4-metric's Christoffel symbols (no ADM split assumed): screened, clock free, K(Q)'s stress vanishes at Q = 1 and the equations are Einstein's; static 1PN gives gamma = beta = 1, xi = zeta2 = zeta3 = zeta4 = 0 (unique solution of the derived coefficient equations); the action has no alpha_c a^2 or c2 term, so A2's KM3 density is its alpha_c -> 0 khronometric neighbour (beta = 1 for every alpha_c) | `PPN.static_linear`, `PPN.newton_constant`, `PPN.beta_one`, `PPN.beta_readoff`, `PPN.beta_value`, `PPN.beta_control`, `PPN.alpha2_bps_vs_fj`, `PPN.nordtvedt`, `PPN.mercury`, `PPN.screen_ppn`; (A2) `PNDerive.extrinsic_static`, `PNDerive.christoffel_conformal`, `PNDerive.ricci_trace`, `PNDerive.R3_conformal`, `PNDerive.accel_sq`, `PNDerive.density_static`, `PNDerive.radial_jets`, `PNDerive.ibp_radial`, `PNDerive.EL_n_formula`, `PNDerive.EL_z_formula`, `PNDerive.ansatz_derivs`, `PNDerive.series_n`, `PNDerive.series_z`, `PNDerive.coeff2_limit`, `PNDerive.coeff2_zero`, `PNDerive.beta_from_action`, `PNDerive.linear_symbols`; (PNX1) `PNX1.TQ_zero_at_one`, `PNX1.charge_zero_at_one`, `PNX1.rhoQ_formula`, `PNX1.static_ppn_unique`, `PNX1.zetas_zero`, `PNX1.xx_consistent` | **PROVED (PARTIAL: (a) the variation of the covariant action (A) is sympy (PNX1), not Lean (Mathlib has no Lorentzian curvature of a general metric); A2's Lean derivation starts from the ADM density; (b) the Euler-Lagrange expression of a radial Lagrangian nonlinear in the field is used as the stationarity condition: ELV1's proved first variation covers k(r) L(psi') + j(r) psi only; (c) the linear system's fluxes are read off the quadratic density for plane waves, not varied in Lean; (d) zeta1 and alpha3 follow from 'the screened equations are Einstein's' plus GR's literature PPN, and the Nordtvedt and Mercury combinations are literature; (e) a clock held against a moving source is INCONSISTENT without a holding force (PNX1 S-hold / U-hold: NOT DERIVABLE; missing: the P-sector's khronon current / rule 6's standing clock) [A20, HCK1 A1: NO-GO IN CLASS Z for any zero-stress holder, Lean implication from Z1-Z4 (`HCK1A1.N1_no_go`, `N2_no_go_D1`); completion in class S is the candidate P18M, not adopted]; (f) the static held clock adds a Helmholtz mu_K^2 term (not PPN form))** | P12, P13, S12a, S12b |
| S13a | a conserved current dilutes as a^-3 (cold dust, rules 2, 3) | `Cosmo.conserved_comoving`, `Background.dust` | PROVED | P9 |
| S13b | the K(Q) clock's FRW energy is dust plus an a^-6 remainder; the stiffness stress vanishes on FRW; Y-gating | `Cosmo.frw_dust_QX17B`, `Cosmo.ac2q_frw_stress_zero`, `Cosmo.Y_gating` | PROVED (algebra of QX17B, L297) | - |
| S13c | H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L; Omega_m = (1 + X) Omega_b | `Cosmo.friedmann_share`, `Cosmo.omega_m_share`, `Background.expansion` | PROVED | P9, P10, **P11 (FITTED)** |
| S13d | (A1) CMB-era perturbations: the linear fluid equations are CDM's exactly at w = c_s^2 = eps = 0; pressure bound; Y-gated coupling has zero linear coefficient; Poisson source rho_b (delta_b + X delta_c); EdS modes. (A2) the cold species' moment hierarchy truncated at any l_max (velocity parameter v = q k/eps): at v = 0 every moment l >= 2 has zero derivative and stays zero from zero data, and l = 0, 1 are CDM's equations exactly | `Perturb.cdm_reduction`, `Perturb.pressure_bound`, `Perturb.y_gating_linear`, `Perturb.gated_equations`, `Perturb.poisson_source`, `Perturb.omega_share`, `Perturb.eds_growing`, `Perturb.eds_decaying`; (A2) `Hierarchy.cold_moments_frozen`, `Hierarchy.cold_moments_stay_zero`, `Hierarchy.cold_reduction` | **PROVED (PARTIAL: the photon / neutrino Boltzmann hierarchy, recombination and the line-of-sight projection are CLASS / CAMB numerics; COMPLETE-WITH-NUMERICS is NOT awarded, because the CO1 run used compiled CLASS, whose right-hand sides cannot be extracted and compared (FROZEN_CRITERIA_A2 section 2); the fluid and hierarchy equations' form is literature (conformal Newtonian gauge, Ma-Bertschinger); X itself is fitted)** | P10, **P11 (FITTED)**, S13b |
| S14a | static-law health: F' > 0 (no ghost), (x mu)' > 0 (elliptic), (y nu)' > 1 (QUMOND well-posed), nu' < 0 | `Law.F_prime_pos`, `Law.ellipticity`, `Law.ynu_hasDeriv`, `Law.ynu_deriv_gt_one`, `Law.nuB_hasDeriv`, `Law.nuB_deriv_neg` | PROVED | P1 |
| S14b | (A1) khronon / light-cone health: K'' = 2 mu^2 >= 0; FRW scalar kinetic matrix; sigma eliminated; Minkowski tensor 1/(16K) > 0, omega^2 = k^2; criterion B; criterion A's FAILS content; G8b one cell. (A2) the Minkowski scalar sector: KM1's system is the Euler-Lagrange system of a symmetric quadratic form in (phi, s, psi); eliminating the two constraints leaves A omega^2 - B k^2 with A = (8 + 12 eps)/eps > 0 (no ghost) and B = 4 (2 - alpha)/alpha > 0 (no gradient instability) for eps > 0, 0 < alpha < 2; c_s^2 = eps (2 - alpha)/(alpha (2 + 3 eps)) > 0, the zero of KM1's determinant; a ghost for -2/3 < eps < 0. G8b's multi-cell discretised chain and its bounded-operator continuum chain restated and compiled on the spine | `Health.KQ_taylor`, `Health.KQ2_nonneg`, `Health.kin_entries`, `Health.sigma_eliminated`, `Health.tensor_minkowski`, `Health.tau_advances`, `Health.no_closed_chain`, `Health.critA_outside_cone`, `Health.g8b_one_cell`; (A2) `Scalar.km1_rows`, `Scalar.km1_symmetric`, `Scalar.quad_EL`, `Scalar.reduced_scalar`, `Scalar.scalar_healthy`, `Scalar.dispersion_is_det`, `Scalar.ghost_if_eps_neg`; `G8b.H2N5.C1_chain`, `G8b.H2N5.C2_chain_from_Y`, `G8b.H2N5.Cont_chain` (with H2N4's `Tc_inv_antitone`, `Td_assembly`, `Td_floor`) | **PROVED (PARTIAL: G8b's continuum hypotheses H-W, H-R, H-T (Mathlib has no Sobolev spaces with boundary conditions, no closed quadratic forms or representation theorem, no Friedrichs extension); the quadratic action's derivation from the covariant khronometric action is KM1's sympy; non-FRW backgrounds are C5's WKB numerics; NOGO2's media are not re-proved)** | P13 (the khronon sector's Lagrangian lines, C5) |
| S15 | counted once: M_tot = (1 + X) M_b; baryon fraction 1/(1 + X) = 100/641 | `Cosmo.counted_once`, `Cosmo.counted_once_value`, `FormB.hot_baryon_fraction` | PROVED from the rule | P15, **P11** |
| S16 | rule 6: v*(z) = v*(0) H0/H(z) falls with H; R_3 and the joint | `Cosmo.vstar_scaling`; (A2) `P16Joint` (structure), `P16Joint.join`, `P16Joint.continuous_at_R3`, `P16Joint.monotone_slow`, `P16Joint.total_slow`, `P16Joint.total_fast`, `P16Joint.lensing_inside`, `P16Joint.vstar_falls` | **POSTULATE (P16, physics not derived by the action; FORM6: not constructible in the action family)**, stated exactly as the Lean structure `P16Joint` (v*(0), H(z), R_3 > 0, a monotone continuous reference shape S with S 0 = 0, S R_3 < 1, S -> 1); its consequences are PROVED: the two branches join at R_3, the slow profile is continuous there and monotone, the total is X M_b on both branches (counted once), inside R_3 the lensing mass is M + M_ph = nu M (G11, G13), v* falls as H grows | P16 (v*(0) and the R_3 fraction FITTED) |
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
| G0 (G0b) one covariant action | FAILS / FAILS | S2-S4 (`flux_from_F`, `spherical_law`, `ELV1.radial_stationary_iff`, `ELV1.D3.formB_stationary3_iff`): the static law (spherical, and the 3-D field equation on boxes) comes from one action by a proved variation | Rule 6 is the exact postulate P16 (A2), not derived from the clock's flow. JCL1/FLD1 numerics give 1-7 %. Spine gap. |
| G1 Cassini quadrupole | PASSES / PASSES | S12b `screened_inside` (Newton inside L*), S12a | AX1's Q2 number; L* fitted (P14) |
| G2 wide binaries | FAILS / FAILS | S12a `newton_relative`, S12b `screened_*`, S5 | CQ2/C6 solvers; Gaia data |
| G3 PPN gamma, beta; planets | PASSES / PASSES | S11a `lensing_equals_dynamics` (P12), S12a, S12c; (A1) S12d `static_linear` (gamma = 1), `beta_one` / `beta_value` (beta = 1), `screen_ppn`, `nordtvedt`, `mercury` | (A2) the PN field equations are derived from the static density (`PNDerive.series_n`, `series_z`, `beta_from_action`); residual = the ADM split, matter coupling, general nonlinear first variation (S12d); V3W numerics; (PNX1) the covariant action's own PN equations derived by sympy (screened: Einstein's), not Lean |
| G4 c_T = c | PASSES / PASSES | S12c `cT_clock` | Jacobson's formula is P13 (literature); V3W number |
| G5 lensing slip | PASSES / PASSES | S11a (slip = 0 under P12) | V3W number for the residual slip |
| G6 outer globular clusters | PASSES / PASSES | S12b, S5 | D10 numerics; L* >= 21.7 / 22.9 pc is P14's fit |
| G7 no dark-matter particle | PASSES / PASSES | structural: `FormB`, `Background` contain no particle field; the cold component enters only as X rho_b in P10 | - (definitional) |
| G8 health H1-H3 | PASSES / PASSES (criterion A FAILS beside) | S14a (static law); (A1) S14b `kin_entries`, `sigma_eliminated`, `tensor_minkowski` (G8a), `g8b_one_cell` (G8b), `tau_advances`, `no_closed_chain`, `critA_outside_cone` (G8c) | (A2) the Minkowski scalar sector (`Scalar.scalar_healthy`) and G8b's chain (`G8b.H2N5.C1_chain`, `Cont_chain`) are on the spine; residual = G8b's continuum hypotheses; C5's non-FRW numerics |
| G9 alpha1 = alpha2 = 0 | PASSES / PASSES | S12c `alpha1_clock`, `alpha2_zero_locus`; (PNX1) `PNX1.derived_zero_at_c14_zero` | AX1 leaf tilt number; FJ formulas no longer needed for alpha1, alpha2 (PNX1 derives them) |
| G10 (G10a-d) rotation curves, RAR | FAILS / FAILS (G10c) | S4 `spherical_law`, S5, S6, S7 `btfr_limit`, S8 footings; S2b `ELV1.D3.formB_stationary3_iff` (the 3-D field equation behind the disc numerics is the action's); (A1) S10c-disc `cylinder_exact`, `qumond_projection`, `phantom_negative_iff` | (A3) the first QUMOND solve and decaying uniqueness PROVED (`Newton.newton_poisson`); remaining: the second solve (S10c-disc residual). Graders QX8, RTG10, LAW2 (regression T0, T1 pass). SPARC, HUD, AGC 114905 data. |
| G11 (G11a) galaxy-galaxy lensing | FAILS / FAILS | S11a `lensing_mass`, S10a `phantom_point` (PD1 regression T4), S15; (A1) S10c-disc `phantom_density3` | Rule 6 layout is the postulate P16 (A2: `P16Joint.lensing_inside`, `total_slow`); KiDS data; FBR1 grader |
| G12 DR4 Milky Way curve | PASSES / PASSES | S4-S8; (A1) S10c-disc `qumond_projection` | Non-spherical MW model (S10c-disc residual); DR4 data; LFL1 |
| G13 (G13a) outer cluster shear | FAILS / FAILS | S11a `lensing_mass`, S11b `conformal_cancel` (MUT2 erratum), S15 `counted_once` | ZN4/RTG13 shear model; cluster data |
| G14 CMB era | PASSES / PASSES (by construction) | S13a `conserved_comoving`, S13c `friedmann_share`, `Background.expansion`; (A1) S13d `cdm_reduction`, `pressure_bound`, `y_gating_linear`, `poisson_source`, `omega_share`, `eds_growing` | X fitted to the CMB (P11); Boltzmann numerics (S13d residual) |
| G15 registered DR4 wide-binary label | CANNOT BE DECIDED WITH DATA IN HAND | as G2 | DR4 data; sigma_b |
| G16 MW vertical field, pulsar accelerations | NOT DECIDED (by Carl's decision 12-07n) | S4-S8 (law, footings); (A1) S10c-disc `slab_exact` (the vertical field near a disc is the law exactly, under the slab's symmetry) | Finite-disc corrections to the slab (S10c-disc residual); RKZ/PSR1 numerics; pulsar data |

**Gaps after A2 (the rows that keep the spine PARTIAL are S2b, S10c-disc, S12d, S13d, S14b):**
- (i) S2b: CLOSED in 3-D on any bounded open set, field nulls included (ELV1 A1 + A2). Residual: phi assumed C^2 on
  R^3 (C^1 for the weak form); unbounded domains; existence.
- (ii) the non-spherical field equation: DERIVED from the action (ELV1 A1/A2, any bounded open region, nulls
  included). Its solution for discs: slab, cylinder, projection form PROVED (A1); uniqueness on boxes PROVED (ELV2).
  (A3) QUMOND's first solve PROVED on R^3: the Newtonian potential of a C^2 compactly supported density is C^2,
  solves Lap u = 4 pi G rho everywhere, decays, and is the unique decaying C^2 solution (`Newton.newton_poisson`,
  `Newton.poisson_unique_decaying`; Mathlib's convolution calculus, polar integration and integration by parts, a
  regularized kernel and a weak maximum principle).
  (A4) The second solve split without Riesz transforms: the monopole part is exactly a gradient with a closed-form,
  log-growing potential (`Split.monopole_gradient`, `Split.Phi0_log_growth`), and the remainder W decays like
  abs(x)^-3 for compactly supported densities with centre of mass 0 (`Split.gN_multipole`,
  `Split.phantom_remainder_decay`).
  (A5) No classical C^2 second solve exists (`Solve2.null_no_go`); the weak one is closed for every continuous
  W = O(abs(x)^-3) (`Solve2.phiW_weak`).
  (A6) QUMOND's second solve CLOSED weakly for QUMOND's own field (`Assemble.qumond_weak_solve`; regular monopole,
  continuity of g_N). Residual (S10c-disc): 3-D existence for the action's own (AQUAL) equation, densities without
  compact support.
  (A7) The record's carrier is AQUAL (QX17 action (A)), so the residual stands. QUMOND's own action (bi-potential)
  is derived (`BP.bipotential_EL`, `BP.qumond_EL`); it would close this row only if the carrier were changed to C5.
  (A8) Discrete AQUAL PROVED: existence, uniqueness and EL of the lattice minimiser (`LAT.formB_lattice_existsUnique`,
  `LAT.formB_lattice_EL`). Residual narrowed to the continuum limit: H^1 / Dirichlet traces, Poincare, weak lower
  semicontinuity, Rellich, lattice-to-continuum convergence.
- (iii) S9: CLOSED in its scope. a0 enters only on FRW, so the FRW Bianchi identity (ELV1) is all the step uses; the
  general-spacetime identity is not claimed (no Levi-Civita / Riemann tensor of a general metric in Mathlib).
- (iv) S12d: the PN field equations are now DERIVED from the static density in Lean (A2 `PNDerive`); residual = the
  ADM split and matter coupling's form, the general first variation of a nonlinear radial Lagrangian, literature PPN
  formulas.
  PNX1 (`../PNX1_pn_from_action/RESULT.md`): the PN equations of action (A) itself are derived by sympy to the PPN
  orders. In the screened regime they are Einstein's (gamma, beta MATCH KM3; alpha1 MATCH; alpha2 MISMATCH in formula
  with KM3 and P13, whose constants form B's action does not contain; the derived alpha2 = 0 passes). The held-clock
  moving case is NOT DERIVABLE.
- (v) S13d: the cold hierarchy's CDM identity PROVED for every l_max (A2); residual = photon / neutrino Boltzmann,
  recombination, line of sight (compiled CLASS: COMPLETE-WITH-NUMERICS not available).
- (vi) S14b: the Minkowski scalar sector PROVED (A2); G8b's multi-cell chain now compiles on the spine; residual =
  the continuum hypotheses H-W, H-R, H-T and the covariant derivation of the quadratic action.
- (vii) S16 and (viii) S12b: now exact POSTULATES (P16, P14), labelled physics not derived by the action; every
  formula-level consequence PROVED from them.

(vii) and (viii) close as postulates. The five PARTIAL rows' residuals are all Mathlib gaps (PDE on R^3, Lorentzian
curvature, Sobolev spaces and unbounded operators, infinite ODE hierarchies) or compiled numerics.

## Final table (addendum A9, Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A9.md`, origin caee3c3eb9)

**Addendum A10 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A10.md`, origin 4db953bd9c; amendment
`FROZEN_CRITERIA_A10_AMENDMENT_V2F.md`, origin c065921872).** Two rows regraded with A9's frozen words, words not moved:
S10c-disc OPEN -> PROVED-DISCRETE (a variational solver that minimises A8's lattice functional, Lean
`DRV1.VAR.variational_lattice_existsUnique`; graded rows rerun; no HLZ1 word changes) and S13d OPEN ->
COMPLETE-WITH-NUMERICS (P17). S2b, S12d, S14b stay OPEN; what would close each is stated at the end of this file.

Words and rules: FROZEN_CRITERIA_A9.md section 1. Every row graded once.

| step | A9 word | Lean modules | residual (OPEN rows) |
|---|---|---|---|
| S1 | **PROVED** | DRV1/FormB, DRV1/Spine, DRV1/Background |  |
| S2a | **PROVED** | DRV1/Law |  |
| S2b | **PROVED** (A25; OPEN from A9 to A24) | ELV1, ELV1.D3, DRV1/Spine, DRV1/Law, SOB1 (Direct to Functional), FEX1 to FEX6 and A25's join (`../../closure_2026_12_22/FEX1_field_everywhere`, `FEX5_field_smooth`, `FEX6_every_shape`, `astra_63_push/gravity`, `drv1_a25_join.lean`, `drv1_a25_reader.lean`; not in the `lean_2026` library) | (A25) On all of space, for form B's static action (P1). **The equation is the action's:** for matter that is measurable, bounded and zero outside some ball, a C^1 potential is at rest for the action on every bounded open region if and only if it solves div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho, tested with every smooth function of compact support (`DRV1.A25.restIsEquation`; the same in an independent reader's own definitions, `Reader.myJ1`). **There is one state of rest:** if that matter is nowhere negative, the action has a state of rest on all of space with a C^1 potential and nothing else pulling from far away, and among C^1 potentials only one, up to a constant (`DRV1.A25.oneStateOfRest`). **For round matter it is row S4:** if the matter is smooth, nowhere negative and round about the origin, grad phi is nu(g_N/a0) g_N, straight outward, at every point but the centre (`DRV1.A25.roundIsRowS4`); the acceleration is its opposite. No theorem of the literature is taken on trust: existence and uniqueness are FEX1's, FEX2's and FEX6's (`FEX1.fieldEverywhere`, `FEX2.oneField`, `FEX6.oneFieldEveryBody_all`), the C^1 potential FEX5's and FEX6's (`FEX5.interiorC1`, `FEX6.edges_all`), the tie to the action A25's. For matter nowhere negative, r times the pull tends to sqrt(G M a0) far away, straight inward, whatever the body's shape (`Reader.rest_flat`, from `FEX6.flatFarAway_all`; no rate). **Not in the theorem:** (1) Anything that moves in time; and P1 is chosen, not derived. The action on record since 26 December 2026 is another one, and this row says nothing about it. (2) Matter without an end, point masses, infinitely thin discs, and matter whose density grows without bound. For matter that is negative anywhere only the first statement is proved. (3) A body that something far away pulls. "Nothing else pulls" means here that the field differs from the field of a smooth round lump of the same mass by a finite energy; that every field which merely fades out far away meets this is not proved. Without the condition uniqueness fails: empty space already has two states of rest, no pull and a uniform pull (`DRV1.A25.oneWithoutAlone_false`). (4) The equation at every single point. That is proved for a potential that is C^2 on all of space and matter continuous on the region's closure (`ELV1.D3.formB_stationaryU_iff`), but the state of rest of a smooth round body with matter at its centre has no C^2 potential (`Reader.rest_noC2`, from `FEX5.Sh.no_C2_potential`), so for galaxies the equation is the integrated one. (5) At rest means that the first variation of the action is zero. That the state also has the least energy, counted from a smooth round lump of the same mass, is proved for continuous matter that is nowhere negative (`Reader.rest_least`, from `FEX1.tied`, which says what is counted); for matter with edges it is not stated. (6) A C^1 potential on a box with walls: not proved; inside the box it would follow from Lieberman's theorem (`SOB1.Box.LiebermanC1`, a Prop). On boxes there is exactly one minimiser and it solves the integrated equation (`SOB1.Box.aqual_existsUnique`, `aqual_weak_EL`); no step of the spine is read as needing more there. The text of A11 to A23 on this row is in this file at 7df2ad1a9b and in the sections below. |
| S2c | **PROVED** | DRV1/Field |  |
| S3 | **PROVED** | DRV1/Law |  |
| S4 | **PROVED** | DRV1/Law, DRV1/Field, DRV1/Spine, ELV1 |  |
| S5 | **PROVED** | DRV1/Law, DRV1/Spine |  |
| S6 | **PROVED** | DRV1/Law, DRV1/Spine |  |
| S7 | **PROVED** | DRV1/Scale, DRV1/FormB |  |
| S8a | **PROVED** | DRV1/Scale |  |
| S8b | **PROVED** | DRV1/Scale, DRV1/FormB |  |
| S8c | **PROVED** | DRV1/Scale, DRV1/FormB |  |
| S8d | **PROVED** | DRV1/Scale, DRV1/FormB |  |
| S8e | **PROVED** | DRV1/Scale |  |
| S9 | **PROVED** | DRV1/Scale, ELV1.FRW |  |
| S10a | **PROVED** | DRV1/Phantom |  |
| S10b | **PROVED** | DRV1/Phantom, DRV1/Spine |  |
| S10c | **PROVED** | DRV1/Phantom, DRV1/Law |  |
| S10c-disc | **PROVED** (A24, Carl's decision of 2026-12-27; PROVED-DISCRETE from A10 to A23) | DRV1/Disc, DRV1/ELV2, DRV1/Newton, DRV1/Split, DRV1/Solve2, DRV1/Assemble, DRV1/Closure, DRV1/Lattice, DRV1/Variational, SOB1/Functional, GRD1 (the 39 files of `../../closure_2026_12_22/GRD1_grid_goes_to_law`, not in the `lean_2026` library) | (A24, GRD1) The continuum limit is PROVED for the lattice of rings and layers that A10's graded disc rows were computed with. Every grid has exactly one state of least energy (`GRD1.latticeSolution`). When the cells shrink and neighbouring cells become equal in width, it goes to the law's own state of least energy, in energy, potential and field, and that state is the only one and solves the law's equation (`GRD1.solverGoesToLaw`; with the program's own 3 x 3 point cell masses `GRD1.solver_as_run`); Gamma-convergence, both halves (`GRD1.gammaToLaw`); the limit solves the equation in space (`GRD1.solutionInSpace`). On SOB1's boxes, in every dimension, the cube lattice goes to `SOB1.Box.aqual_existsUnique`'s minimiser (`GRD1.boxLatticeGoesToLaw`). Scope: matter alike all round the axis and mirrored in the plane, inside a cylinder; fixed walls with once continuously differentiable wall values; density square integrable (with the program's cell masses: bounded, and continuous at almost every point); mean square over the cylinder; no rate. **Not in the theorem:** (1) the program's outer wall sits on the first cell edge beyond a set distance, so it moves a little with the grid; (2) its wall values are joined by straight pieces and use the summed cell masses; (3) the weights of the SPARC gas rings are fitted again on each grid; (4) it stops on a test of the gradient, not of the energy (33 of the 954 solves missed it; A10 did not use them); (5) a graded number is a single value, in the plane or at one height, and no rate says how near a graded grid is, whose neighbouring cells differ in width by up to 5 per cent; (6) the walls stay at a finite distance, with a point mass's potential on them (the field on all of space is row S2b's, PROVED since A25; that this answer goes to that one as the walls move out is not proved); (7) a disc's graded shift is measured against nu(g_N/a0) g_N, and that Newtonian field is solved on the same grid by the ordinary linear scheme, which GRD1 does not treat. **Numbers that stand beside it:** for (5) and (7), 8 of the 954 solves repeated whole with cells half as wide gave the graded numbers back to 1.7e-05 dex (GRD1); for (1) and (6), six discs with the wall twice as far out moved by at most 2.1e-10 dex (HLZ1's ladder, with its own solver, canonical only); for (4), two different starts end in the same state to 6.3e-15 (A10, V3, two cases). (2) and (3) have no test of their own. By a strict reading of A9's words on scope the row could have stayed PROVED-DISCRETE; it is PROVED on A11's line for this row and Carl's decision. If one of the seven is found to move a graded number, the row is graded again |
| S11a | **PROVED** | DRV1/Lensing, DRV1/Spine |  |
| S11b | **PROVED** | DRV1/Lensing |  |
| S12a | **PROVED** | DRV1/Solar |  |
| S12b | **POSTULATE (P14, restated in A11; its number L* FITTED)**; flag RESOLVED by Carl's decision (2026-12-10): P14 stays POSTULATE as A9's words grade it; SKY1's PROVED (PARTIAL) relabel is not applied (`CARLS_DECISION_2026-12-10_P14_STAYS_POSTULATE.md`) | DRV1/Solar, DRV1/Rules, SKY1, BHS1 (Join, Motion) | graded by A9's rule in A11: (A) does not derive the step as the scorecard uses it. SKY1: the screen's linear kernel is Lean (`SKY1.lam_par`, `lam_perp`, `pole_iff`, `kernel_q0`), the nonlinear 3-D stiffened solve is numerics (QX17C, C6, D10, LSB1, SSG1), and inside L* the action gives g - g_N = G M / L*^2, not 0. BHS1 A1/A2: (A) admits P14's structure for every R as a weak solution, but the unique regular static clock is the held one (the law everywhere), and neither motion nor the cosmic clock forces R. The branch, the weak class and R = L* are selected, not derived. MUT2 erratum E2 dropped (SKY1). A12 (BHS1 A3, gamma_L kept): A2's weak free-radius shells exist only at gamma_L = 0; with gamma_L = K L*^2/2 > 0 they do not exist and (A)'s screen is the stiffened held clock (QX17C, LSB1; SKY1), not a join. So the A11 reason is corrected: P14 is not a selection among (A)'s solutions at the fitted L*; it is the scorecard's radius step standing in for the stiffened screen, which (A) gives only numerically (nonlinear 3-D) and with g - g_N = G M / L*^2 inside L*, not 0. Word unchanged (POSTULATE). The A11 cross-lane item (SKY1 vs BHS1 on gamma_L) is closed: BHS1 A3 keeps gamma_L and agrees with SKY1's placement |
| S12c | **PROVED** | DRV1/Solar, PNX1 |  |
| S12d | **OPEN** | DRV1/PPN, DRV1/PNDerive, PNX1, BHS1 | the covariant variation is sympy (PNX1; Mathlib has no Lorentzian curvature of a general metric); the held clock against a moving source: NOT DERIVABLE in A15, NO-GO IN CLASS Z in A20 (A15, HCK1: P18 as written is INCONSISTENT for a source moving in the cosmic frame at every mu_K != 0; its unique consistent completion P18H, a holder with sigma = -rho_Q, gives linear GR; the static Helmholtz reading holds only for sources at rest, where Mars bounds mu_K <= 1.417e5 / Mpc in Lean) (needs the P-sector khronon current, or a postulate named by Carl; candidate P18 in this file, not adopted); items (b)-(d) and (f) of its row. BHS1 A1: the held clock is the unique regular static clock around a star (C = 0), so the held-clock premise is consistent with (A) in the static class, but the Newton-inside screen the solar-system numbers need is not (a held clock carries the a0 boost to the centre). BHS1 A2: the held clock is admitted wherever the clock stops relative to the body; where it stops is not set by (A). The 3-D moving case with shells is OPEN (BHS1) (A20, HCK1 A1: residual (e) reads NO-GO IN CLASS Z, a Lean implication (`HCK1A1.N1_no_go`, `N2_no_go_D1`) from Z1 the contracted Bianchi identity (standard, not Lean), Z2 conserved matter, Z3 the K(Q) Noether identity and D1's E_tau = 2 k m_K2 v_z A_h00 (sympy), Z4 zero holder stress; class P(A) NO-GO (screened: class Z; unscreened: the record's Mars bound); class S: COMPLETION EXISTS (graded) for the mirror holder, candidate P18M, not adopted; P18's zero-stress clause is excluded given Z1-Z3) (A22, HCK1 A3: P18M health updated in the candidate block; P18M not adopted; S12d stays OPEN) |
| S13a | **PROVED** | DRV1/Cosmo, DRV1/Background |  |
| S13b | **PROVED** | DRV1/Cosmo |  |
| S13c | **PROVED** | DRV1/Cosmo, DRV1/Background |  |
| S13d | **COMPLETE-WITH-NUMERICS (P17)** (A10) | DRV1/Perturb, DRV1/Hierarchy | R3n and R3n2 FAILED as frozen (counted as failures); R3n3 (CAMB approximations off / late) PASSED 1.03e-6 vs 1e-3; P17 names the numerics |
| S14a | **PROVED** | DRV1/Law |  |
| S14b | **OPEN** | DRV1/Health, DRV1/Scalar, DRV1/G8bChain, SOB1/Forms, HLT1, ELV1/Wave4, Hardy3, Energy4, Morawetz4 | H-W, H-R, H-T DISCHARGED ON T^3 for constant media (complex scalars) (A16, SOB1 A4: `SOB1.Torus.g8b_chain_T3`); on G8b's shell, modulo the H^1_D form domain (Prop `FormDomain`, Poincare-Friedrichs) and the pointwise-to-operator bound of the medium; R^3 open (no gap). Box / Dirichlet / real analogues PROVED (SOB1): `SOB1.Box.bw_bounded`, `spectral_gap` (B-W); `bt_lower`, `bt_upper`, `bt_symm` (B-T); `br_existsUnique` (B-R, Lax-Milgram). G8b's statements need the graded spherical shell with a Neumann inner face, over complex scalars. The quadratic action's derivation is KM1's sympy. Non-FRW static backgrounds at PN order: HLT1 (quadratic action exact; Omega^2 = rho_tau (k^2/chi - K), chi > 0, no gradient instability where rho_tau >= 0, bounded soft-side rate in host-field lobes; Lean HLT1, 11 theorems); residual beyond-PN, the covariant full-metric quadratic action about P0 != 0, nonlinear stability. SKY1's flagged conjugate pair: closed as an ARTEFACT (HLT1 B0) (A22, ELV1 A3: on R^3 G8b's spectral chain does not lift (no gap); it is replaced by gapless health, PROVED as sub-statements outside the counts: the energy identity and conservation of E = (1/2) int (K psi_t^2 + G grad psi . grad psi) for K psi_tt = div(G grad psi), any time-independent C^1 symmetric medium, compactly supported C^2 solutions (`ELV1.D3.energy_identity`, `energy_conserved`, `km1_energy_conserved`); E >= 0 and coercivity (`energy_nonneg`, `energy_coercive`); flat and medium Hardy (`hardy3`, `hardy3_medium`); the Morawetz multiplier identity and, for Neon's f = r/(r+R) on Minkowski, a positive bulk at every x != 0 (`morawetz_identity`, `morawetz_neon_identity`, `morawetz_neon_bulk`). OPEN on R^3: the integrated local energy decay (stated as the Prop `ELV1.D3.MorawetzIntegration`, which is the decay bound itself, so DRV1 does not write PROVED MODULO for it, A22-D2); the weighted Hardy inequality of the degenerate galaxy medium; Morawetz for the uniaxial host and the galaxy; finite propagation speed (assumed via compact support); KM1's reduction off Minkowski (C5 numerics). A14's word does not apply) |
| S15 | **PROVED** | DRV1/Cosmo, DRV1/FormB |  |
| S16 | **POSTULATE (P16; v*(0), the R_3 fraction FITTED)** | DRV1/Cosmo, DRV1/Rules | A11 note (BHS1 A2, information only): with q_c > 0, (A) joins a held law zone to the Hubble-flow clock at r_j >= 0.4^(1/3) r_0, r_0 = (GM/q_c)^(1/3), a free constant (Sun 111-122 pc, MW-like galaxy 0.44-0.48 Mpc); reverse orientation to P14; not forced, so P16 stays a postulate |
| S17 | **FITTED (L*)** | DRV1/FormB |  |
| S18 (A11, new) | **OPEN** (A27: what light does around the hole is proved now; one clause on clocks in the graded sentence was false) | `OPR2.row_S18`, `OPR2.clock_not_forced` (`../../closure_2026_12_22/OPR2_black_hole_row`), HIL1, FEQ1, BHW1, BHS1; A26's joins `drv1_a26_join.lean`, `drv1_a26b_join.lean` and its reader's `drv1_a26_reader.lean`; A27's `drv1_a27_rays.lean`, `drv1_a27_clocks.lean` and `drv1_a27_corner.lean` on `drv1_a27_flow.lean`, `drv1_a27_hole.lean` and `drv1_a27_motion.lean`, and its second reader's `drv1_a27_reader.lean` (namespaces `DRV1.A26`, `DRV1.A27`, `A26Reader`, `A27Reader`; not in the `lean_2026` library) | (A27) **Why it is open.** The sentence frozen for grading says of Painleve-Gullstrand time that it "exists where f is at most 1". If M and Lambda have opposite signs, that is false at one radius: f = 1 there, the flow of that clock has no derivative, and so there is no smooth clock (`pgCorner`). A27's second reader found it. By A27's rules one false clause keeps the row OPEN, and DRV1 will not propose this row again. The clause is about clocks, not about light. For M > 0 and Lambda >= 0, the hole of this row, it is true: f is below 1 at every radius (`holeBelowOne`). The text below is mended there and at the other points the reader named. In this form it has not been graded. **What is proved (Lean, standard axioms).** (a) *The hole.* Schwarzschild-de Sitter means the round metric -f dt^2 + dr^2/f + r^2 dOmega^2 with f = 1 - 2M/r - Lambda r^2/3, where Lambda is the constant in (A), continued smoothly across f = 0. For every M > 0 and Lambda >= 0, action (A) has it as a vacuum solution that stays the same while its clock runs, at every radius r > 0 and at all times of that clock, with the clock on Painleve-Gullstrand time (Q = 1, A = 0, P = 0, charge 0). The axis, the inside and the horizons that this clock crosses, if there are any, are in it. It is stationary for every smooth variation of all fields with compact support, on all of space but the centre (`OPR2.hole_stationary`, `cartesian_hole`, `chart_is_all_but_centre`). *No other round metric:* with P = 0, no multiplier, no matter and a smooth round clock of unit rate, a smooth round metric that stays the same while the clock runs can only be Schwarzschild-de Sitter, with some constant M, which may be zero or negative (`radiusFree`, `radiusLine`; with the radius as coordinate if and only if, `metricForced`, `sameHole`; the same in an independent reader's own definitions, `A26Reader.myJ1`). The one kind of exception, for Lambda > 0, is a space whose area radius is 1/sqrt(Lambda) everywhere (`otherSpace`). (b) *The clocks.* On any connected range of radii where f stays below some bound the clock can be another (`clockFree`, `OPR2.clock_not_forced`). Under the same conditions every smooth round clock will do whose flow crosses the radii with (dr/dT)^2 = E^2 - f, for one constant E > 0, and no other smooth round one (off the axis; `everyClock`, `sameHole`; that a smooth round clock of unit rate on this space has the form these theorems start from is by hand). Painleve-Gullstrand time is E = 1. On an open connected range of radii it exists if and only if f is below 1 all over the range, or space is flat (`pgExactly`). None of these clocks has a universal horizon (`noUniversalHorizonAtAll`). (c) *Where light can circle.* Light runs on the null geodesics of the metric (P3). For M > 0 and Lambda >= 0 it can circle in the hole's equator at r = 3M if and only if 9 M^2 Lambda < 1, and at no other radius (`circles`). (d) *What light does*, at Lambda = 0, for M > 0, with the clock on Painleve-Gullstrand time, falling inward, followed to the clock's future. A ray is a curve here, a null geodesic of the hole's own metric, in any plane, followed as far as it goes (`wholeRays`). Take a ray from far away: one that is at some moment beyond r = 3M and moving inward. That is the same as coming from infinity (`A27Reader.from_far_means_from_infinity`). Its impact parameter is the size of its angular momentum over its energy, which is the distance at which it would pass the centre if it went straight on from far away (`impactMeaning`). Below 3 sqrt 3 M the ray falls in and ends at the centre (`fallsIn`). Above, its distance from the centre shrinks to a least value, larger than 3M, and then grows without end (`turnsRound`). At exactly 3 sqrt 3 M it comes ever closer to r = 3M and never gets there (`windsDown`). So it comes inside the horizon if and only if its impact parameter is below 3 sqrt 3 M (`exactlyIf`). A ray that moves inward at r = 3M or nearer falls to the centre, whatever its energy and angular momentum (`closeIn`). The second reader wrote the three cases in their own definitions and proved that both readings say the same (`A27Reader.r1_iff`, `r2_iff`, `r3_iff`). **Three sentences on this row have failed.** The first (A26) left out the space of constant radius. The second (A26) said of all light from outside the hole what is true of light from far away (`oldClause_false`). It was also wrong about the clocks, and A26 took that for a point of wording: it left out the clock that stands still where f is largest, for M > 0, Lambda > 0 and 9 M^2 Lambda < 1 (`oldClocks_false`), and the resting clock of flat space, and it did not say that it spoke of round clocks. The third (A27) is the one above. **Limits.** (1) Action (A) is chosen, not derived. The action on record since 26 December 2026 is another one, and this row says nothing about it. (2) Outside: P other than 0, matter, clocks of another rate, clocks that are not round (there are some; by hand), and clocks that do not run along with the time symmetry, such as one that reads only the radius inside the hole. (3) "Can only be", and the clocks with E other than 1, are proved off the axis and chart by chart; the hole itself is proved on the axis too. From the free radius to Schwarzschild-de Sitter's line element the proof is off the horizons (`radiusLine`); with the radius as coordinate it crosses them (`sameHole`). (4) Not in it: r = 0, where the curvature diverges; the bifurcation spheres and the second outside, which this clock does not reach. At Lambda = 0 it runs to minus infinity on the way there from outside, and the clock that falls outward runs to plus infinity (`BHS1H.A10.Tp_atBot`, `Tm_atTop`); from inside the hole, and for Lambda > 0, that is by hand. For M > 0 and Lambda > 0 there are horizons only if 9 Lambda M^2 <= 1, and beyond the outer one the clock that falls inward covers the side that contracts. (5) That the space of constant radius is one space (Nariai's) and holds no hole is said by hand; Lean gives its radius. (6) The join with a region where the law of galaxies holds, where the clock has to stand still, is not in this row: no regular static solution of (A) that does both was found (BHS1 A1 to A3). P14 puts it in by hand (row S12b, POSTULATE), and row S12d needs it settled. (7) That the hole is stable is not claimed. (8) The law of galaxies is not tested here: with P = 0 the functions W and F drop out (they need W(0) = W'(0) = F(0) = 0, a slope of F at 0 and continuity near 0, which the law's W and the raw F have on both footings, `OPR2.law_qualifies`), so it is the hole of ordinary gravity. (9) That light runs on the metric's null geodesics is P3, not a result. Light is followed at Lambda = 0 only, and for the clock that falls inward. For Lambda > 0 the row says where light can circle and no more, and of the time-reversed hole it says nothing. A picture of a black hole is no part of it: 3 sqrt 3 M is the edge of the shadow in Schwarzschild's metric, and what a telescope sees depends on where the light comes from. No step of the spine uses light around the hole. The older texts of this row are in this file at 01a6bd2aa2 (A11 to A23) and at 72167f5f98 (A26), and in the sections below. |

Counts (34 rows) after A10: PROVED 26, PROVED-DISCRETE 1 (S10c-disc), COMPLETE-WITH-NUMERICS 1 (S13d), POSTULATE 2,
FITTED 1, OPEN 3. (A9: PROVED 26, PROVED-DISCRETE 0, COMPLETE-WITH-NUMERICS 0, POSTULATE 2, FITTED 1, OPEN 5.)

**SPINE CLOSED: NO** (three OPEN rows: S2b, S12d, S14b).
**SPINE COMPLETE: NO** (also S10c-disc's continuum limit and S13d's P17).

Counts after A11 (A9's words; 34 rows): PROVED 26, PROVED-DISCRETE 1, COMPLETE-WITH-NUMERICS 1, POSTULATE 2 (P14,
P16), FITTED 1, OPEN 3 (S2b, S12d, S14b). With the new row S18 (35 rows): OPEN 4. The S12b flag (SKY1's PROVED (PARTIAL) label) is RESOLVED by Carl's
decision (2026-12-10): P14 stays POSTULATE; the relabel is not applied. Counts and words unchanged.

**SPINE CLOSED: NO** (A11: S2b, S12d, S14b; S18 too).
**SPINE COMPLETE: NO.**

Counts after A24 (A9's words; 34 rows): PROVED 27, PROVED-DISCRETE 0, COMPLETE-WITH-NUMERICS 1 (S13d), POSTULATE 2 (P14, P16),
FITTED 1, OPEN 3 (S2b, S12d, S14b). With S18 (35 rows): OPEN 4. **SPINE CLOSED: NO. SPINE COMPLETE: NO.**

Counts after A25 (A9's words; 34 rows): PROVED 28, PROVED-DISCRETE 0, COMPLETE-WITH-NUMERICS 1 (S13d), POSTULATE 2 (P14, P16),
FITTED 1, OPEN 2 (S12d, S14b). With S18 (35 rows): OPEN 3. **SPINE CLOSED: NO. SPINE COMPLETE: NO.**

Counts after A26: the same. S18 was graded again and stays OPEN, now only for a sentence on light (section A26).

Counts after A27: the same. S18 was graded once more and stays OPEN: what light does around the hole is proved now, but the graded sentence had a false clause on clocks (section A27).

All postulates in one place (POSTULATES.md; FITTED: P6 kappa = 1/2, P11 X = 5.41, P14's L*, P16's v*(0) and R_3
fraction; P17 named in A10 for S13d's numerics):
- P1 | P-action: The static sector's Lagrangian is AQUAL with F(s) = s - 2 sqrt s + 2 log(1 + sqrt s). It is the same law as QX17B's W in Legendre form.
- P2 | P-EL: The radial field equation is the action's Euler-Lagrange equation in divergence form: d/dr [r^2 mu(g/a0) g] = 4 pi G r^2 rho.
- P3 | P-matter: Matter couples to the metric only. The baryons' Newtonian field obeys Gauss: g_N = G M / r^2 with M' = 4 pi r^2 rho.
- P4 | P-regularity: r^2 (mu(g/a0) g - g_N) -> 0 at the centre.
- P5 | P-tie: a0 is kappa times a monomial in (c, G, rho).
- P6 | P-kappa: kappa = 1/2
  - A12 no-go note (DeepSeek ENTROPY1, rebuilt by DRV1: 35 theorems on standard axioms, mutant fails; Python 66/66 PASS, twins fail): no coefficient-free pi-even horizon count at a horizon that exists in this spacetime gives D = 16 pi/kappa^2 = 64 pi, so kappa = 1/2 cannot be derived that way (the pi-parity obstruction; every SdS horizon has Lambda r_h^2 < 3, so the 1/2 surface-gravity count at a real horizon gives D < 24; the 1/2 lives at R* = c/sqrt(G rho), outside every SdS horizon). P6 stays POSTULATE-FITTED; word unchanged.
- P7 | P-footing: rho is rho_DE = Omega_L rho_crit (canonical) or rho_crit (alt).
- P8 | P-Lambda: rho_Lambda has zero time derivative. This is the Bianchi identity's content when Lambda couples to no field (AZT1 P2).
- P9 | P-charge: One conserved current (rules 2, 3): n' = -3 (a'/a) n on FRW.
- P10 | P-Friedmann: H^2 = (8 pi G / 3)(rho_b + X rho_b + rho_L), with H = a'/a. The clock sector adds no stress on FRW.
- P11 | P-share: X = 5.41 units of charge per unit of baryons
- P12 | P-noslip, P-lensing: Phi = Psi (the traceless equation carries no scalar term). Light bends by grad(Phi + Psi) in the weak field.
- P13 | P-aether: The Foster-Jacobson alpha1, alpha2 and Jacobson's c_T^2 = 1/(1 - c13) for Einstein-aether, under the clock's map c1 = K_B, c3 = -K_B, c4 = c14 - K_B.
- P14 | P-screen (restated in A11, reason corrected in A12): Newton inside a length L*, the law outside, as a radius step (`DRV1.P14Screen`). Action (A) does not derive the step: at gamma_L = 0 it admits P14's structure as weak shells for every R but selects none (BHS1 A2); at gamma_L = K L*^2/2 > 0 those shells do not exist (BHS1 A3) and (A)'s screen is the stiffened held clock, solved numerically on record (QX17C, C6, D10, LSB1, SSG1; linear kernel in Lean, SKY1), leaving g - g_N = G M / L*^2 inside L*. L* FITTED. (MUT2 erratum E2 dropped: it concerns MUT2's body-keyed member.)
- P15 | rule 5: Counted once: a hot system holds X times the baryons that fell into it.
- P16 | rule 6: The joint: in systems slower than v*(z), the law's halo inside R_3 and the reference layout outside.
- P17 | numerics (A10, S13d only): standard photon-baryon-neutrino Boltzmann physics and recombination as integrated by CAMB 1.6.6; its approximation switches are bounded by the C_l check (production vs approximations off / late: TT 0.018, EE 0.026, TE 0.019 cosmic variance, line 0.1).


### A10: what would close the remaining OPEN rows (texts only; FROZEN_CRITERIA_A10.md section 3)

**S2b (continuum existence and regularity of the AQUAL field).** Mathlib definitions and theorems that would close it:
(1) the Sobolev space H^1_0(U) = W^{1,2}_0(U) of a bounded open U subset of R^3 (weak derivatives, the completion of
C_c^infinity in the H^1 norm, as a Hilbert space); (2) the Poincare inequality on H^1_0(U); (3) weak sequential
compactness of bounded sets in a Hilbert space plus Mazur's lemma (weak lower semicontinuity of the convex functional
integral F(|grad phi|^2) + rho phi): with (1)-(2), these give existence and, with strict convexity, uniqueness of the weak
minimiser (the continuum twin of A8); (4) Rellich-Kondrachov (compact embedding H^1_0 -> L^2), needed for the
continuum limit of the lattice (Gamma-convergence) rather than for existence; (5) C^{1,alpha} regularity for
quasilinear elliptic equations (Uraltseva / DiBenedetto / Tolksdorf), needed to recover the C^1 (weak form) or C^2
hypothesis under which `ELV1` proves the stationarity <=> EL equivalence. None of (1), (2), (4), (5) is in Mathlib.
**S14b (G8b's continuum hypotheses).** H-W needs (1) above plus the trace / boundary-condition machinery (H^1_0 as
the form domain); H-R needs closed, densely defined, semibounded quadratic forms on a Hilbert space and the
representation theorem (Kato's first representation theorem: one self-adjoint operator per closed form); H-T needs
the Friedrichs extension of a semibounded symmetric operator and the form-order comparison (H >= K as forms implies
the operator bound on the form domain). Mathlib has bounded self-adjoint operators and positivity (used by
`G8b.Cont_chain`) but no unbounded closed forms, representation theorem or Friedrichs extension. The quadratic action
itself is KM1's sympy (a separate residual of the same row).

**S12d: candidate postulate for Carl to accept or reject (not adopted).**
> **P18 (held clock).** In a screened region the khronon is held to the cosmic frame (chi = 0, its tilt relative to
> the CMB rest frame set to zero) by a holding force that acts only on the khronon, exerts no force on matter and
> carries no stress-energy at first post-Newtonian order, also when the source moves relative to that frame.

What it would close: PNX1's S-hold / U-hold moving-source regime (now INCONSISTENT, NOT DERIVABLE) becomes a posed
problem whose alpha1, alpha2 can be derived (the held clock's static case already gives gamma = 1 and the Helmholtz
00 equation). What it would not close: residual (a), the covariant variation is sympy (PNX1), not Lean; so S12d
would stay OPEN under A9's rule until that variation is in Lean or Carl counts the CAS step. Accepting P18 is Carl's
decision; it is a new physical input, and the PNX1 held-clock sizes (constant anomalous acceleration
G M mu_K^2 / 2) would then need the planetary-ephemeris check PNX1 flagged.

**S12d: candidate P18M (A20, from HCK1 A1; not adopted; the postulate count stays 2).**
> **P18M (mirror holder).** In a screened region, action (A) carries the mirror term
> -sqrt(-g) mu_K^2 (Q' - 1)^2/(2K) + sqrt(-g) lambda (tau - tau'). On shell tau' = tau, T^M = -T^Q, the clock's
> equation is empty and the metric equation is Einstein's.

- Status: candidate. It replaces P18, whose zero-stress clause `HCK1A1.N1_no_go` excludes given Z1-Z3.
- HCK1's data words: PASS on both footings (Mars 0.173 of the bound, P14's hedgehog only; Cassini gamma; binary
  pulsars alpha-hat1, alpha-hat2; G1).
- Health checks it needs before it can even be tested against data (A20, frozen; none run):
  - **H1 (definition).** The screen-boundary switch, built: a local, covariant rule for where the term is on, with
    junction conditions. Without it P18M is not a defined theory; it inherits P14's boundary (S18 OPEN).
  - **H2 (no ghost, nonlinear).** A Dirac constraint analysis of (tau, tau', lambda) with gravity, to all orders. It
    must show that no mode propagates with negative kinetic energy, and that lambda's freedom and the emptied clock
    equation are pure gauge.
  - **H3 (well-posed).** A well-posed Cauchy problem after gauge fixing, across the H1 boundary too.
  - **H4 (no boundary stress).** The boundary layer's stress-energy, bounded and re-graded on Mars, Cassini gamma,
    the pulsars and G1, on both footings.
- Health status after A21 (HCK1 A2, criteria c95799a505, result 720f4fbfad):
  - **H1: CONSISTENT IN CLASS W; NOT TIED TO P14's L* (OPEN).** The class is a step or smooth sigma(Psi), with Psi
    algebraic in non-clock fields. Class C (built from the clock) is INCONSISTENT. Lean holds the layer algebra only.
  - **H2: MET FOR P = 0 INSIDE THE SCREEN; R1 OPEN.**
    - Lean holds the finite-dimensional reduction: first class at s = 1 (3 constraints, 0 modes); coefficient
      (1 - s) a >= 0 iff s <= 1.
    - The field level is sympy: P18M with a switch is (A) with mu_K^2 -> (1 - s) mu_K^2.
    - R1, strong coupling of P-sector fluctuations at cubic order, is not graded.
  - **H3, H4: NOT RUN.** HCK1's J4 layer sizes are kept per footing, for H4.
  - Still needed before any data test: H1's tie to L*, R1, H3, H4. Candidate, not adopted; postulates stay 2.
- Health status after A22 (HCK1 A3, criteria 771121156b, result 3eea5d5dae):
  - **H1, tied to L*:** FOUND in class W_g for an isolated point mass (a distance reader: the law reader r_P
    outside, the Kretschmann reader r_g inside, exact; `HCK1A3.L2a_law_reader`, `L2b_kretschmann_reader`; unique
    at L* for 0.1 to 1e6 Msun on both footings, sympy / mpmath scan). NO-GO in class W_P (P-sector and matter,
    any derivatives; `L1_no_unique`, `L1_two_radii`), which contains A21's class W. P14 is not derived: P = 0 is
    not a state of (A)'s P-sector where A != 0 (`L3_P_zero_needs_A_zero`). Embedded (Sun in the Milky Way) the
    reader reads the Galaxy at L* (Psi/L* about 380): not tied there. The reader uses third metric derivatives.
  - **R1: SAFE** with P14 imposed (no P mode inside, no interacting clock mode). Beside, with (A)'s P-sector kept
    inside: Lambda_s = 7.1e-4 / 7.8e-4 eV (1/Lambda_s = 0.28 / 0.25 mm), not P18M's graded reading.
  - **H3: NOT DECIDED.** The screen is GR (Choquet-Bruhat, cited); the K(Q) symbol has c_s^2 = 1 - 1/Q,
    unchanged by the switch (`L4_symbol`, `L4_degenerate_and_sign`); with the J term growth is bounded at short
    wavelength (`L4b_bounded_growth`). Not done: the junction Kreiss-Lopatinskii condition, (A)'s own nonlinear
    estimate, the higher-derivative layer of the W_g reader.
  - **H4: CTS1 branch PASSES** on both footings (`L5_tidal`, `L5b_cts1_mars`). **Constant branch NOT DECIDED**:
    embedded, the bound fails Mars by 17.6x and G1 by 20.7x; the central estimate passes (2.5e-5).
  - Still needed before any data test: H1 for embedded sources, H3's three items, the constant branch's
    embedded layer stress (or the CTS1 branch chosen). Candidate, not adopted; postulates stay 2; P14 stays a
    POSTULATE.


## A11: lane patches, consequence rows and one closure theorem (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A11.md`, origin 7e46b39304)

Applied: SKY1 (S12b text, E2 dropped), HLT1 (S14b non-FRW text; SKY1's conjugate pair closed as ARTEFACT, HLT1 B0),
SOB1 (S2b, S10c-disc, S14b through A2 R2-R4), BHS1 base / A1 / A2 (new row S18; notes on P14, S12d, P16), BHR1
(consequence rows). No word moved: S2b stays OPEN (narrowed), S10c-disc stays PROVED-DISCRETE, S14b and S12d stay OPEN,
P14 and P16 stay POSTULATE, S18 is OPEN.

**Why P14 does not drop to "derived with FITTED L*".** The test frozen in A11 section 2: (A) must force the screened
branch, the weak class and R = L* in every system with no input beyond the number L*. It does not. BHS1 A1: the unique
regular static clock around a star is the held one, which gives the law everywhere, so the screened branch is a
choice; BHS1 A2: the screened structure is a weak solution for every R, and neither motion nor the cosmic clock forces
R; SKY1: only the linear screening kernel is Lean and, inside L*, (A)'s stiffened screen leaves g - g_N = G M / L*^2.
What remains is a selection, now stated exactly (P14 above). [A12 correction: BHS1 A3 shows the weak shells exist only at gamma_L = 0; at the fitted L* (gamma_L > 0) (A)'s screen is the stiffened held clock, so P14 is the radius step standing in for it; see the S12b row and P14.] Residual named for P14: the 3-D moving case with shells
(BHS1 OPEN).

**Consequence rows (not spine rows; not counted).**

| row | word | Lean | postulates used |
|---|---|---|---|
| C1 r_M = sqrt(G M / a0) | PROVED | `BHS1.rM_sq`, `BHS1.rM_unit` | P5-P7 (a0 through the tie), with kappa FITTED |
| C2 King-type M-sigma in form B | PROVED (relative to its two inputs) | `BHR1.weight_formB`, `weight_formB_R`, `M_sigma_of_balance`, `rinfl_over_rM_sq` | P1-P4 through the law's rule-4 form g_N = g^2/(a0 + g), P5-P7; plus two inputs outside the spine, named as antecedents: an isothermal King tracer and Eddington balance |
| C3 T_H(a0) | PROVED (identity) | `BHR1.TH_at_a0` | P5-P7; the surface-gravity form kappa_s = c^4/(4 G M) is Schwarzschild's (S18) |
| C4 7a Newtonian-limit shift bound (Gaia DR4 dormant holes) | PROVED (the bound); the per-system numbers are BHR1 A1 numerics | `DRV1.StaticSphere.newton_limit` (0 <= g - g_N <= a0); BHR1 has no Lean for 7a | P2-P4, P5-P7 |

BHR1.lean is copied byte for byte to `fable_independent_2026/lean_2026/DRV1/BHR1.lean` so the DRV1 library can import
it (BHR1's own file is untouched).

**One closure theorem: `DRV1.CC.chain_closure` (`DRV1/ChainClosure.lean`).** `#print axioms`: [propext,
Classical.choice, Quot.sound] (`drv1_a11_axioms.out`). MUTATE twins: dropping the `StaticSphere` hypothesis
(`drv1_a11_mutate_M1.out`) or the `P14Screen` hypothesis (`drv1_a11_mutate_M2.out`) fails, as predicted. These
twins fail at elaboration (the dropped name is unbound); they show that each postulate is named in the statement,
not that it is logically indispensable to every conjunct. Build `lake build DRV1.ChainClosure`, peak RSS 3.4 GB.

The theorem's hypotheses, which are the boundary of the theory as stated in Lean:
1. `P : FormB` and `f : Footing`: P1 (F, through muB / nuB), P5 (the tie a0 = kappa c sqrt(G rho)), P6 kappa = 1/2
   (FITTED), P7 (footing), P11 X = 5.41 (FITTED), L* (FITTED), and the data G, c, H0, Omega_L.
2. `S : StaticSphere P.G (P.a0 f)`: P2 (radial EL), P3 (Gauss for the baryons), P4 (regularity at the centre).
3. `Bg : Background P.G P.H0 P.X`: P9 (one conserved current), P10 (Friedmann with the share X).
4. `ρΛ`, `hP8`: P8 (rho_Lambda constant in time).
5. `scr : P14Screen`: P14 (the screen, L*).
6. `J : P16Joint`: P16 (the joint; v*(0), the R_3 fraction FITTED).
Explicit antecedents inside the conjuncts they limit (named residuals and outside inputs):
7. R3-H: delta <= |grad u| a.e. on the cut-off region (strong EL a.e., S2b).
8. R4-H: a C^2 representative of the box minimiser (pointwise EL, S2b).
9. P12 / P13 as the KM3 O(e^2) field equations at gamma = 1 (beta = 1, S12c).
10. Eddington balance (C2).
Not in the theorem, because they are not Lean statements: S13d's P17 (Boltzmann numerics), the sympy steps of S12d,
S14b (KM1) and S18, the lattice-to-continuum limit (S10c-disc), domains other than boxes (S2b), H-W / H-R / H-T (S14b).
Conclusion: 20 conjuncts, the PROVED rows' Lean statements and C1-C4: the spherical law nu; the Newtonian-limit bound;
a0 on both footings; a0 constant on FRW; the background expansion; the 3-D EL on every bounded open region (C^2
fields); continuum AQUAL on every box (existence, uniqueness, weak EL; strong EL a.e. under R3-H; pointwise under
R4-H); Newton's Poisson solve and the QUMOND second solve on R^3; PPN gamma = 1, beta = 1; the khronon health pieces
(tensor sector, scalar kinetic term); P14's and P16's content; S18's Lean algebra; C1-C3.


## A12 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A12.md`, origin 9891f9504e)

No count or word changes: 26 PROVED, 1 PROVED-DISCRETE, 1 COMPLETE-WITH-NUMERICS, 2 POSTULATE (P14, P16), 1 FITTED,
3 OPEN over 34 rows, 4 OPEN with S18. **SPINE CLOSED: NO. SPINE COMPLETE: NO.**
- **S18 (BHS1 A3).** Patch applied; the stealth hole survives (A)'s gamma_L F(Pi) term for every gamma_L >= 0. OPEN
  (sympy reduction), reason unchanged.
- **P14 reason corrected.** A11's restatement leaned on A2's free-radius weak shells; BHS1 A3 shows they exist only at
  gamma_L = 0, while the fitted L* > 0 means gamma_L > 0, where (A)'s screen is the stiffened held clock. P14 is now
  stated as the radius step that stands in for that screen. Word POSTULATE (Carl's decision 2026-12-10, f454a9faaf).
  The A11 SKY1 / BHS1 cross-lane item on gamma_L is closed.
- **Footing-label erratum.** `drv1_a1_regress.py` held canonical and alt a0 swapped (canonical is the Omega_L rho_crit
  footing, 9.360324825027975e-11; alt 1.1312035414413022e-10). Fixed forward with an erratum comment; rerun to
  `drv1_a1_regress_erratum.out` (the old output stays): every check PASS; the only differences are the two
  `lawField == pd1.py:glaw` lines, whose numbers trade footing labels (2.153e-16 / 2.165e-16); slab and cylinder lines
  identical (scale-free). Checked for footing dictionaries: all 35 `drv1_*.py`; only `drv1_regress.py` (correct) and
  `drv1_a10_used.py` (word lines, correct) hold one; A8 / A10 scripts read HLZ1's `A0_SI` (correct).
- **ENTROPY1 (DeepSeek, untrusted, rebuilt here).** No-go note beside P6 (kappa); word unchanged.
- **JOINTS J3 (DeepSeek, untrusted, read and checked).** The EL sign agrees with this file's statement of (A)'s weak
  limit, div[mu grad Phi] + mu_K^2 Phi = 4 pi G rho_b (checked by hand: L = -(a0^2/K) F(X) + mu_K^2 Phi^2/(2K) - rho Phi
  gives (mu Phi')' + mu_K^2 Phi = K rho). It exposes a scope gap this file did not state: **every PROVED continuum and
  lattice statement for the static field (S2b's ELV1 / SOB1 results, A8 / A10's lattice functional, the QUMOND solve,
  `DRV1.CC.chain_closure`) is the mu_K = 0 sector of (A)'s weak limit**; f_B(t) = 2 F(t^2) has no Phi^2 term. With
  mu_K != 0 the operator is Lap + mu_K^2 (Helmholtz, indefinite) and the box functional loses coercivity once the
  box exceeds the Poincare scale (J3: about 648 AU at its mu_K). mu_K = 0 is what FPC1's premises force (FPC1 A5); it
  is now stated as the scope of those rows, not a new postulate, and no word changes.
- **Not taken:** DeepSeek's G13a flip and 11/4/2 card (VG13 0fd650223c: 10/4/2/1 stands); DIAL1's 16/3 CMB pass
  (a footing recalibration only Carl can decide; XKP1 stands).

## A13: the mu_K != 0 static sector (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A13.md`, origin f848593438)

Verdict: **the window is a theorem; form B's own flux is not inside it.** A9's counts and words are unchanged
(26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO). New modules `DRV1/MassShift.lean` (namespace
`DRV1.MS`) and `DRV1/ChainClosureMuK.lean`; 16 theorems, each `[propext, Classical.choice, Quot.sound]`
(`drv1_a13_axioms.out`), 0 sorry, peak RSS 3.3 GB; no lakefile edit.

| item | statement (Lean) | A13 word |
|---|---|---|
| (a) window, any real Hilbert space | `shifted_existsUnique`: Phi continuous, midpoint strongly convex (modulus mu), Phi >= (mu/2)\|a\|^2 - c0, Poincare \|T a\|^2 <= lambda_1^-1 \|a\|^2, 0 <= mu_K^2 < mu lambda_1 => exactly one minimiser of Phi - (mu_K^2/2)\|T.\|^2 + l; `shifted_weak_EL`: it solves D(u;z) - mu_K^2 <Tu,Tz> + l z = 0 | **PROVED (mu_K != 0, inside the well-posed window)** |
| (b) sharp converse, constant mu | `unbounded_above_window`: mu_K^2 > mu lambda_1 => E unbounded below (no minimiser); `flat_at_window`, `not_unique_at_window`: mu_K^2 = mu lambda_1, l(e) = 0 => E constant along the mode, never a unique minimiser | **PROVED** |
| (c) SOB1 boxes, constant mu | `box_existsUnique`, `box_weak_EL` (mu <grad u, grad z> - mu_K^2 <u,z> + <rho,z> = 0 on H^1_0), `box_unbounded`, `box_not_unique` with the first sine mode `e1` (`e1_eig`: lambda_min <U u, U e1> = <u, e1>), lambda_min = pi^2 sum 1/L_i^2: -mu Lap u - mu_K^2 u = 4 pi G rho is well posed iff mu_K^2 < mu lambda_min | **PROVED (mu_K != 0, inside the well-posed window)** |
| (d) closure | `DRV1.CC.chain_closure_muK`: A11's `chain_closure` whole conclusion (`type_of%`) and (a), (c) inside, (c) above, (c) at the edge, the window as an explicit antecedent | **PROVED (mu_K != 0, inside the well-posed window)** |
| (d) A8-type lattices | covered by (a) when the lattice energy is strongly convex (finite-dimensional spaces are complete) | PROVED for strongly convex f; **OPEN for A8's own f_B** |
| form B's flux mu(x) = x/(1+x) with mu_K != 0 | mu_min = inf mu = 0 at a field null, so the window mu_K^2 < mu_min lambda_1 is empty on any region holding a null; no existence or uniqueness theorem | **OPEN** (route: Rellich compactness of U, SOB1 `rellich`, plus SOB1's direct method for existence at mu_K^2 < lambda_1 in the large-field normalisation; uniqueness has no monotonicity argument at nulls) |

MUTATE (predicted FAIL, both fail): M1 drop the window hypothesis (`assumption` fails); M2 claim unboundedness inside
the window (type mismatch, `m2 < mu lambda_min` vs `mu lambda_min < m2`).

**Physics (`drv1_a13_window.py`, `.out`, `.json`).** Cube of side L: L_max = pi sqrt(3 mu_min) / mu_K; mu_K does not
depend on the footing; mu_min = form B's mu at the row's outer radius (canonical / alt a0); box = 2 R_out. This applies
the linear window at mu_min: a necessary reading, not a certificate for form B.

| mu_K on record | L_max at mu = 1 | solar system (50 AU) | SPARC disc | HUD | group | cluster |
|---|---|---|---|---|---|---|
| P9, 1e9 / Mpc (adopted) | 1122 AU | inside | outside (L_max 423 / 390 AU) | outside (136 / 124 AU) | outside | outside |
| RPS1 BBN floor, 8.89e6 / Mpc | 0.61 pc | inside | outside | outside | outside | outside |
| RPS1 KiDS-host ceiling, 0.063 / Mpc | 86 Mpc | inside | inside | inside | inside | inside |

Same words on both footings (canonical / alt mu_min differ by ~15 %). At the adopted and BBN-floor mu_K every graded
galaxy, group and cluster row lies outside even the linear window, by 5 to 9 dex; there the PROVED static rows hold
only in the mu_K = 0 sector (A12's scope note), which FPC1 A5's premises force. Only at mu_K at or below RPS1's KiDS-host
ceiling would every row sit inside, and there form B's own operator is still OPEN.

## A14 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A14.md`, origin 88edf9acbc)

Verdict: **no A9 count or word changes** (26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO).
**Form B's own flux with mu_K != 0 on boxes: PROVED (existence, mu_K^2 < lambda_1); UNIQUENESS FAILS (PROVED, witness
rho = 0).**

**Item 1: SOB1 A3 (criteria 33bf06dd4d, result 9d1c299c03).**
- Checked here (`drv1_a14_sob1a3_axioms.lean`, `.out`): the eight cited theorems use only `[propext, Classical.choice,
  Quot.sound]`. `LiebermanC1` is a `def ... : Prop` and enters only as a hypothesis. `SOB1/Coco`, `NirFlux` and
  `Lieberman` contain 0 sorry. The patch was applied to S2b's A9 final-table residual text (above).
- **Reading 1 (A9's words; the row word): S2b OPEN.** An unproved classical theorem carried as a hypothesis is not
  PROVED under A9. Non-box domains are not addressed. Residual narrowed: R3-H discharged (data rho in H^1_0); R4-H
  reduced to Lieberman's theorem on boxes; non-box domains open.
- **Reading 2 (new disclosed word, frozen in A14 only, not in the counts): S2b-box PROVED MODULO NAMED CLASSICAL
  THEOREM** (Lieberman, Comm. PDE 16 (1991) 311-361, Thm 1.7). On a box, form B's AQUAL minimiser has a C^1
  representative on every interior set and satisfies div(mu grad u) = 4 pi G rho a.e., for rho in H^1_0(Q) and
  essentially bounded. S2b as a whole stays OPEN under both readings (non-box domains, R^3).
- **S14b: unmoved (OPEN).** A3 proves regularity of the static minimiser. S14b's residual is G8b's H-W / H-R / H-T on
  the graded spherical shell with a Neumann inner face over complex scalars. No A3 statement discharges any of them.

**Item 2: form B with mu_K != 0 on SOB1's boxes (`DRV1/FormBMass.lean`, namespace `DRV1.FBM`).**
26 theorems, each `[propext, Classical.choice, Quot.sound]` (`drv1_a14_axioms.out`), 0 sorry, peak RSS 3.2 GB, no
lakefile edit. Energy E_m(a) = int c fB(|Grad a|/a0) - (m/2)||U a||^2 + <rho, U a> (`Em`; `Em_eq_Saq`: SOB1's AQUAL
functional with g = 0, minus the mass term). Large-gradient modulus kappa_K = 2c/a0^2 (1/(4 pi G) for `formBCoef`).
mu_K^2 = m/kappa_K.

| item | Lean | A14 word |
|---|---|---|
| T1 direct method with a compact mass term (l^2, weights with finite sublevel sets) | `exists_min_mass`, `J_null` (W.J maps bounded, coordinatewise-null sequences to norm-null ones: finite head + tail <= R^2/M) | PROVED |
| T2 existence, 0 <= m < kappa_K lambda_min (mu_K^2 < lambda_1) | `formB_mass_exists` (coercivity from fB(t) >= (1 - eps) t^2 - 1/eps, eps = (kappa_K - m/lambda_min)/(2 kappa_K)); `formB_mass_weak_EL`: int <K.Df(Grad u), Grad z> - m <U u, U z> + <rho, U z> = 0 | **PROVED (existence, mu_K^2 < lambda_1)** |
| T3 above the window | `formB_mass_unbounded`: m > kappa_K lambda_min gives E_m unbounded below along the first sine mode (fB <= t^2); no minimiser | PROVED |
| T4 uniqueness | `formB_mass_not_unique`: for every m > 0 and rho = 0, E_m never has exactly one minimiser. E_m is even (`Em_neg`), and fB(s) <= (2/3) s^3 (`fB_le_cube`) with dominated convergence (`Phi0_small`) gives E_m(t e1) < 0 = E_m(0) for small t, so every minimiser u is nonzero and -u is another | **UNIQUENESS FAILS (PROVED, witness rho = 0)** |
| edge m = kappa_K lambda_min; non-box domains; uniqueness for rho != 0 | none | OPEN |

MUTATE (predicted FAIL; both fail): M1 drops the window hypothesis from T2 (`assumption` fails); M2 claims exactly one
minimiser at rho = 0 inside the window (`assumption` fails for the uniqueness clause).

**What T4 means (information only).** With form B's own mu and any mu_K > 0, the empty box's static ground state is
not phi = 0. mu -> 0 at a null makes the gradient energy cubic at small amplitude, so the -mu_K^2 phi^2 term wins and
the minimiser is a nonzero field (two of them, +-u). The constant-mu (linear) problem of A13 has u = 0 as its unique
empty-box minimiser inside the window. Form B's mu_K != 0 static sector is therefore not a small perturbation of the
mu_K = 0 sector near nulls. This does not change any row: the PROVED static rows are the mu_K = 0 sector (A12 scope
note), which FPC1 A5's premises force.

## A15 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A15.md`, origin 118e6c2398)

Verdict: **no count or word changes** (26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO).

**S18 and BHS1 A4 (criteria 94a7967df8, result 057e79fd86).**
- Checks passed here (`drv1_a15_axioms_bhs1.lean`, `.out`). `stealth_reduced_EL`, `stealth_solves_A` and
  `eh_total_derivative` use only `[propext, Classical.choice, Quot.sound]`. `PalaisStaticSpherical` is a `def ... :
  Prop` entering only as a hypothesis. `BHS1/Reduced.lean` has 0 sorry. Peak RSS 5.7 GB.
- **Reading 1 (A9's words; the row word): S18 OPEN, new reason.**
  - The four reduced Euler-Lagrange expressions of (A) on the static spherical ansatz now vanish on
    Schwarzschild-de Sitter with the Painleve clock, in Lean.
  - This holds with gamma_L F(Pi) kept, for every L*, Lambda, M and mu_K, with K != 0, and for every W, F with
    W(0) = W'(0) = F(0) = F'(0) = 0, at 0 < f < 1.
  - The covariant-to-reduced step is the named premise `PalaisStaticSpherical`.
- **Reading 2 (A14's disclosed word, one word for both rows): the word does NOT apply to S18.**
  - The premise bundles Palais's symmetric criticality (Palais, Comm. Math. Phys. 69 (1979) 19-30, a literature
    theorem) with the restriction of (A) to the ansatz and the total-derivative drop.
  - Those two steps rest on BHS1's K0 check (sympy, with sigma, Pi and ell at 40 digits), not on a Lean or literature
    theorem.
  - Reading 2 is therefore: reduced EL PROVED; covariant step = named premise (a literature theorem plus a
    CAS-checked restriction).
  - The A14 word applies to S2b-box only. The patch's "PROVED MODULO NAMED POSTULATE" is not an A9 or A14 word, and is
    not used.
  - What would earn the word: a Lean proof that BHS1's `ell` is (A)'s restriction, up to a total derivative.
- **Side note (words unchanged).** A2's Lambda-branch numbers are NOT COMPUTED for gamma_L > 0. The Sun's window start
  (about 4 L*) lies inside LSB1's stiff zone, so the branch may shrink or vanish. E_inf < 0 holds on any surviving
  junction.

**S12d and P18 with HCK1 (criteria e8978a6eb2, result 588db0e449).**
- Checks passed here. HCK1.lean was rebuilt from a scratch copy: 10/10 axiom lines standard, 0 sorry
  (`drv1_a15_hck1_rebuild.out`). HCK1_MUTATE fails (exit 1, `drv1_a15_hck1_mutate.out`).
- **S12d OPEN (unchanged).** P18 is not adopted, and the moving-source result is sympy (HCK1 D1). Lean holds the
  obstruction's algebra (`HCK1.held_obstruction`, `holder_cancels`) and the Mars bounds. Residual text replaced as
  the patch proposes:
  - **(e)** Under P18 as written, the linear moving-source system is INCONSISTENT for every mu_K != 0 and every mode
    with k.w != 0. The khronon equation is E_chi = 2 i k m_K2 v_z A_h00, and the diffeomorphism identity then forbids
    all the metric equations. It is consistent only at mu_K = 0 (GR) or v_z = 0.
  - The unique consistent completion P18H is a holder at rest in the cosmic frame with sigma = -rho_Q. It gives linear
    GR (G_N = G, gamma = 1, alpha1 = alpha2 = 0) for every mu_K. It carries stress-energy that P18 excludes.
  - **(f)** The static Helmholtz term holds only for a source at rest in the cosmic frame (the w -> 0 limit is
    discontinuous). On that reading Mars bounds mu_K <= 1.417e5 / Mpc (Lean `HCK1.mars_excludes_constant_branch`,
    `mars_passes_below_ceiling`).
- **Note under candidate P18 (not adopted; data word NOT DECIDED).**
  - P18 is inconsistent for moving sources at mu_K != 0.
  - Its static reading is EXCLUDED on the constant-mu_K branch: at the BBN floor Mars is 3.9e3 times the bound, the
    Saturn-orbit density 1.25e3 times, and DR4 gives r_b 0.52 against 0.2. It survives on CTS1's branch (about
    1 / Mpc).
  - P18H passes every bound on both branches but is a different postulate.

## A16 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A16.md`, origin 7b965b9023)

Verdict: **no count or word changes** (26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO). A14's
disclosed word applies to neither row. Check here: `drv1_a16_axioms.out`, 17/17 declarations on the standard axioms
(4 BHS1 A5, 13 SOB1 A4); peak RSS 5.73 GB; `BHS1/Covariant.lean` and `SOB1/Torus.lean` have 0 sorry and no axiom;
both MUTATE outputs on disk fail as predicted (BHS1 A5 twin exit 1; SOB1 A4 M-gap, M-HT, M-ghost AS PREDICTED).

**S18 and BHS1 A5 (criteria 1e682f331c, same file as local 347bd931aa; result 9d375de0a4).**
- **Reading 1 (A9's words; the row word): S18 OPEN, reason narrowed.** Lean evaluates (A)'s full 4-D equations on
  the explicit Painleve-Gullstrand Schwarzschild-de Sitter chart, with no symmetry reduction and no Palais step:
  - `sds_einstein`: G + Lam g = 0 in all 16 components;
  - `Q_one`;
  - `stealth_covariant`: metric, clock, P and multiplier equations all vanish, for every gamma_L (every L*), Lambda,
    M, mu_K, K != 0.

  A4's `PalaisStaticSpherical` is no longer needed. What stays unproved is the identification of `Eg`, `ET`, `EP`,
  `Elam` as (A)'s Euler-Lagrange equations: the named premise `CovariantELForm`. That premise is a `def ... : Prop`
  entering only as a hypothesis; `stealth_solves_A_covariant` is its one-line application.
- **Reading 2 (A14's word): does NOT apply.** `CovariantELForm` bundles three things:
  - Hilbert's variation of sqrt(-g)(R - 2 Lam), a literature theorem;
  - the mu_K term's algebraic variations, checked against the action in sympy;
  - the P terms' linearity and the P equation, checked with sympy's `euler_equations`.

  Two of its three parts are CAS steps. Reading 2 is therefore: 4-D covariant equations PROVED on the chart, and the
  EL identification is a named premise (literature theorem plus CAS-checked algebraic variations). No new word.
  - Route to the word: prove the mu_K and P variations in Lean. They are finite-dimensional algebraic derivatives in
    g^bc and the P jets, so Hilbert's theorem would remain alone.
  - Route to PROVED: an EL calculus on Lorentzian manifolds. Mathlib has none.
- Side note, words unchanged: A2's Lambda-branch numbers stay NOT COMPUTED for gamma_L > 0.

**S14b and SOB1 A4 (criteria 5b630bc96f, result 3d3aa12ea6).**
- **Reading 1 (A9's words): S14b OPEN.** The final-table residual is replaced as the patch proposes. S14b's statement
  is G8b's chain on the physical domains. On R^3 that chain is OPEN (no gap, J unbounded), and A9 has no
  domain-restricted PROVED.
- **Reading 2:**
  - **(a) S14b-T3 PROVED (on T^3 only; outside the counts).**
    - KM1's scalar sector is healthy mode by mode with the same A, B > 0 for every m != 0 (`km1_mode_T3`,
      `km1_forms_T3`).
    - HLT1's uniform-host chi is bounded below (`host_mode_T3`).
    - H-W, closed form, H-R, H-T are proved for constant media (`torus_HW`, `torus_form_closed`, `torus_HR`,
      `AHinv_apply`, `torus_HT`), and G8b's `Cont_chain` holds (`g8b_chain_T3`).
    - No premise; complex scalars; mean-zero modes.
  - **(b) S14b-bounded: A14's word does NOT apply.** Three reasons:
    - Besides `FormDomain`, the theorem carries the medium's operator bound (`hlo`, `hhi` on M). The patch itself
      names the pointwise-to-operator bound as a step, not an input.
    - `FormDomain` cites Necas 1967 ch. 1, with no theorem number.
    - **Reading check (frozen in the criteria):** the proof of `chain_modulo_formDomain` uses only the existence of a
      complete space W, the isometry Gr and the injective J. It discards both the Poincare-Friedrichs bound and the
      weak-gradient identity (`obtain ⟨W, i1, i2, i3, Gr, J, hJ, -, -⟩`). So the bounded-domain statement does not
      depend on the classical theorem's analytic content, and its link to Omega's PDE is weaker than its name.
      This is information for SOB1; no SOB1 file is edited.
  - **(c) R^3: OPEN.**

**Records beside (no count or word change; not re-run).**
- **DCS1** aa4f65ce5e: at mu_K = 0, A13's well-posedness wall is removed on every box (Lean). The decoupled sector
  itself is EXCLUDED by data (G10a, G11a, G13a, KiDS), both footings.
- **KGD1** e9b4b6a8fe: the data do NOT DECIDE between kappa = 1/2 and 0.4607; a gate needs about 4 % on a0. kappa
  stays FITTED.
- **FDP1** b5a2b2fa16: under linear response, action (A) forbids Model U's charge transfer, f <= 1 (Lean). Beyond
  linear response it is NOT DECIDED.

## A17 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A17.md`, origin 561f0950d7)

Verdict: **no count or word changes** (26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO).
- A16's condition is half met: the mu_K and P variations are now Lean theorems.
- A14's word still does **not** apply to S18. D41 counts as a second premise, and Hilbert's variation carries no
  bibliographic locator.

**Check here.** All passed:
- `drv1_a17_axioms.out`: 18/18 declarations on the standard axioms; peak RSS 5.73 GB.
- `BHS1/Variations.lean`: 0 sorry, no axiom.
- `HilbertVariation` is a `def ... : Prop` entering only as a hypothesis of `stealth_solves_A_hilbert`.
- BHS1's Lean MUTATE fails (`ring failed`; `unsolved goals`).

**S18 and BHS1 A6 (criteria 8520736bfc, same subject as a8a2100725; result 292df73232).**
- **Reading 1 (A9's words; the row word): S18 OPEN, reason narrowed.** Lean now holds three things, for every s = +-1,
  M, Lambda, mu_K, gamma_L (every L*), K, and W, F with W(0) = W'(0) = F(0) = 0:
  - (A)'s matter density as one explicit jet function, with every matter variation as a Mathlib derivative:
    - Jacobi from the written determinant, `det_line`, `Sg_line`;
    - mu_K at any jet, `mu_metric_var`, `mu_clock_var`;
    - the P sector, clock and multiplier at P = 0, `var_*`;
    - the W kink, `W_abs`.
  - The EL operators built from those derivatives vanish on the PG SdS chart: `ELT_zero`, `ELP_zero` through
    `div_identity` and free fall, `ELlam_zero`, and the metric matter EL value `ELg_value`.
  - Combined with A5's `sds_einstein`, `stealth_solves_A_hilbert`.

  Two steps remain outside Lean:
  - (a) `HilbertVariation`: the gravitational EL of sqrt(-g)(R - 2 Lam)/(4K) equals sqrt(-g)(G + Lam g)/(4K);
  - (b) D41: that vanishing of the operators E - d_c E_c + d_a d_b E_ab is stationarity of the action, i.e. the
    Euler-Lagrange integration-by-parts theorem. It is written into `SolvesA`'s definition, not carried as a `Prop`.
- **Reading 2 (A14's word): does NOT apply**, for two independent reasons:
  - **D41 counts as a second premise** (rule frozen in section 2 of the criteria). It is part of S18's assertion
    (solving (A) means stationarity). A16 graded the EL identification itself as the premise. D41 is neither proved in
    Lean nor the content of the one named theorem, and it sits inside a definition rather than a named `Prop`.
  - **No locator:** no author, year or theorem or equation number for Hilbert's variation appears in the file or in
    A6's records.

  Reading 2 reads: the 4-D equations and all matter variations PROVED on the chart; outside Lean are Hilbert's
  variation and the Euler-Lagrange integration-by-parts theorem, both classical.
- **Route to the word (recorded, not graded).** Two steps:
  - give `HilbertVariation` a precise locator;
  - either prove D41 in Lean on the chart (finite integration by parts against compactly supported test variations
    of each slot), or carry D41 and Hilbert as one cited classical statement.
- Side note, words unchanged: A2's Lambda-branch numbers stay NOT COMPUTED for gamma_L > 0.

**Beside, no count or word change:** FDP1 A1 (6f9eac78fa). In Lean, a_c - g = S_x exactly, and TRANSFER FORBIDDEN
extends to any W (m uniform in space). Recorded, not re-run.

## A18 (Carl's decision 2026-12-10; criteria `FROZEN_CRITERIA_A18.md`, origin 5317dffd6c)

Verdict: **no count or word changes** (26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO).
- The **premise condition is MET**: one cited classical statement, everything else in Lean.
- The **locator condition is NOT MET**: section-level only.
- So A14's word still does not apply to S18. The locator is the only blocker.

**Check here.** All passed:
- `drv1_a18_axioms.out`: 7/7 on the standard axioms; peak RSS 5.73 GB.
- `BHS1/Stationary.lean`: 0 sorry, no axiom.
- `HilbertIntegrated` is a `def ... : Prop` entering only as a hypothesis.
- `VarOK` is admissibility: smooth variations with compact support in the chart domain.
- BHS1's Lean MUTATE fails (exit 1).

**S18 and BHS1 A7 (criteria 56ccf09764, byte-identical to 3792fd83ae; result 9d2536d1cd).**
- **D41 is discharged.** For every admissible compactly supported variation of all fields (G^ab, T, P, lambda), Lean
  proves four things:
  - the combined first variation of the density (`first_var_line`);
  - the chart identity, EL . delta-phi + sum_b d_b J_b, with the explicit flux J_b (`chart_identity`);
  - int d_b J_b = 0, hence int (d/d eps L_m) = 0 (`div_integral_zero`, `matter_first_variation_zero`);
  - the interchange d/d eps int L_m = int d/d eps L_m (`action_hasDeriv`).

  `stealth_action_stationary` gives zero total first variation under `HilbertIntegrated` alone. This holds for every
  s = +-1, M, Lambda, mu_K, gamma_L (every L*), K, and continuous W, F with W(0) = W'(0) = F(0) = 0.
- **Reading 1 (A9's words; the row word): S18 OPEN.** The reason: one cited classical statement,
  `HilbertIntegrated`, carried as a hypothesis. That is Hilbert's integrated variation of sqrt(-g)(R - 2 Lam),
  boundary term included. D41 is proved.
- **Reading 2 (A14's word): does NOT apply, on the locator condition alone.**
  - The citation is Hilbert 1915, Nachr. Ges. Wiss. Goettingen, Math.-Phys. Kl. 395-407; Wald 1984 App. E.1; Carroll
    2004 sec. 4.3; Landau-Lifshitz sec. 95. These are page-range and section-level locators, with no theorem or
    equation number (BHS1's D45).
  - A14 requires a theorem number; A17 restated it as a theorem or equation number. A16 refused Necas 1967 "ch. 1" on
    the same ground, so a section, however specific, is refused here too.
  - In substance, S18 now has exactly one cited classical statement and everything else in Lean.
  - **Route (recorded, not graded):** quote one theorem or equation number for the integrated Hilbert variation from a
    copy actually read. With that, the word would apply to the sub-statement "S18 on D6(US)", outside the counts.
- **Scope, recorded, not blocking:**
  - The certified domain is D6(US): r > 0, 0 < f < 1, sin theta > 0. That is the static region between the hole's
    horizon and the cosmological horizon, off the polar axis. The horizon and the interior are not certified.
  - The matter action is finite and stationary for W(0) = F(0) = 0 (BHS1's D46).
- Side note, words unchanged: A2's Lambda-branch numbers stay NOT COMPUTED for gamma_L > 0.

## A19 (Carl's decision 2026-12-11; criteria `FROZEN_CRITERIA_A19.md`, origin b10f1ee23e)

Verdict: **no count or word changes** (26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO). Both
of A18's conditions are now met, so **A14's word applies to the sub-statement S18-chart**, outside the counts.

**Check here.** All passed:
- `drv1_a19_axioms.out`: 8/8 on the standard axioms (seven A7 theorems as rebuilt in A8, and `Sg_line`); peak RSS
  5.73 GB. The statement of `stealth_action_stationary` is printed in full, with hypotheses `HilbertIntegrated`,
  `VarOK` and `hsym`.
- `BHS1/Stationary.lean` has 0 sorry; no BHS1 module declares an axiom.
- `HilbertIntegrated` is a `def ... : Prop` entering only as a hypothesis.
- The A8 Lean MUTATE fails (exit 1).

**S18 and BHS1 A8 (criteria 20a2845881, byte-identical to acc83bf6de; result 431771179b).**
- **Premise condition: still MET.** `HilbertIntegrated` is the only statement outside Lean. `hsym` (symmetric
  delta G^mn) restricts the variation class to (A)'s own metric variations. It is admissibility, like `VarOK`.
- **Locator condition: MET.** All three parts of the frozen rule hold:
  - (a) Equation-level locator: S. M. Carroll, "Lecture Notes on General Relativity", arXiv:gr-qc/9712019v1, ch. 4,
    pp. 114-116, eqs. (4.56), (4.61), (4.65)-(4.67), with (4.66) the cited statement; original Hilbert 1915.
  - (b) An actual copy was read: BHS1's D52 records the coordinating session's reading of the PDF.
  - (c) The premise is no broader than (4.66). The differences are:
    - restrictions: compact support in the chart, smooth, symmetric;
    - a Lean-proved step: the Lambda term through (4.65) = `Sg_line`;
    - a constant factor: 1/(4K).

    A7's non-symmetric extension is removed by `hsym`.
- **Reading 1 (A9's words; the row word): S18 OPEN.** A cited theorem carried as a hypothesis is not PROVED under A9,
  and A9 has no domain-restricted PROVED.
- **Reading 2 (A14's word): S18-chart PROVED MODULO NAMED CLASSICAL THEOREM** (Carroll gr-qc/9712019 eq. (4.66);
  Hilbert 1915).
  - S18-chart: the Painleve-Gullstrand Schwarzschild-de Sitter stealth hole makes (A)'s action stationary under
    every smooth, compactly supported variation of all fields, with symmetric delta g^mn. The variations lie in
    D6(US): r > 0, 0 < f < 1, sin theta > 0, the static region between the horizons, off the polar axis.
  - It holds for every s = +-1, M, Lambda, mu_K, gamma_L (every L*), K, and continuous W, F with
    W(0) = W'(0) = F(0) = 0.
  - Reported beside reading 1, never in the counts, as A14 did for S2b-box.
  - Not applied to S18 as a whole: the horizon and the interior are not certified.
- Side note, words unchanged: A2's Lambda-branch numbers stay NOT COMPUTED for gamma_L > 0.

## A20 (Carl's decision 2026-12-11; criteria `FROZEN_CRITERIA_A20.md`, origin 5e59bf63e4)

Verdict: **no count or word changes** (26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO).
- Reading 2 widens S18-chart to the horizon and the interior.
- S2b on R^3 gains a Lean uniqueness theorem but stays OPEN.
- S12d's residual (e) becomes a Lean no-go plus a candidate postulate P18M, not adopted.

**Checks here.** All passed:
- `drv1_a20_axioms.out`: 21/21 on the standard axioms (16 BHS1H, 5 SOB1.R3U); peak RSS 5.75 GB; exit 0. It also
  prints `US` = {r | 0 < r, f < 1}, the full statement of `stealth_action_stationary` on it (hypotheses
  `HilbertIntegrated`, `VarOK`, symmetric delta G), and `existsUnique_modulo` with `ExistsR3` as a hypothesis.
- `drv1_a20_copy_audit.out`: diff of A5-A7 against `BHS1/H/*`. Besides namespace, import and comment lines, the only
  changes are the `US` definition, the openness proof (Ioo -> Iio) and `hr.2.2` -> `hr.2` (twice).
  `HilbertIntegrated` is unchanged. There is no sorry, axiom or native_decide in `BHS1/H/` or `SOB1/Unique.lean`.
- `drv1_a20_hck1.out`: `HCK1_A1.lean` compiles (exit 0), 9/9 standard axioms, 2.96 GB, 0 sorry.
- `drv1_a20_hck1_mutate.out`: the MUTATE twin fails with 3 errors (exit 1).

**S18 and BHS1 A9 (criteria 28f9fdf9a3, byte-identical twin 563c67ca05; result 20a41732c4).**
- **Reading 1 (A9's words; the row word): S18 OPEN.** The reason is unchanged.
- **Reading 2 (A14's word): S18-chart PROVED MODULO NAMED CLASSICAL THEOREM (Carroll gr-qc/9712019 eq. (4.66);
  Hilbert 1915), now on D6(UH) = {r > 0, f < 1}, sin theta > 0, for each fixed s = +-1.**
  - The premise and the locator are the same as A19's. The copy audit shows that only the domain changed.
  - Covered:
    - the black-hole horizon f = 0;
    - the interior 0 < r < r_b (the s = +1 chart);
    - for Lambda > 0, the cosmological horizon and the region beyond it;
    - the time-reversed s = -1 chart, separately.
  - The clock stays a timelike unit normal at every chart point (`normal_unit`, `Q_one`).
  - Not certified, and the scope left:
    - r = 0;
    - the polar axis (a restriction of the chart);
    - the level f = 1, which occurs only where 2M/r + Lambda r^2/3 = 0 (`f_eq_one_iff`);
    - the bifurcation sphere and the second exterior, which no PG chart of either sign reaches;
    - one statement over a glued maximal extension.

    Which horizon branch each chart crosses is a causal label in words, not Lean.
  - Outside the counts. Not applied to S18 as a whole.

**S2b and P2 with SOB1 A6 (criteria 0dca52ba9e; result b3f2aa58a2).**
- **Reading 1: S2b OPEN.** Existence on R^3 is the Prop `ExistsR3`.
- **Reading 2: A14's word does not apply to S2b on R^3.** `ExistsR3` is not a named published theorem.
- **Sub-statement, outside the counts:**
  - **R^3 uniqueness PROVED.** The class is C^1 weak solutions with difference -> 0 at infinity and
    abs(w) abs(flux difference) <= K abs(x)^-(2+eps). Form B's flux meets the hypotheses (`formB_unique_R3`).
  - `existsUnique_modulo` is PROVED as an implication from `ExistsR3`, in `InClass`.
  - Disclosed with it: C^1 on R^3 is assumed (SOB1 D25), and `InClass`'s orders (K/r, K/r^3) were chosen by
    heuristic (SOB1 D26).
- **P2: unchanged (POSTULATE).** DRV1's P2 is the radial divergence-form EL equation, with no clause at infinity. The
  phrase "decay at infinity" is SOB1's, not DRV1's. `InClass` is recorded as the precise class of S2b's R^3
  uniqueness statement, not as a meaning of P2.

**S12d with HCK1 A1 (criteria aa0d37fac4; result 0913ec946c).**
- **Reading 1: S12d OPEN.** Residual (a), the covariant variation, is sympy. The moving-source field equations are
  sympy, the sqrt(-g) variation is a standard identity not in Lean, and P18M is not adopted.
- **Reading 2: A14's word does not apply.** The steps outside Lean are CAS steps, with no single named theorem.
- **Residual (e), rewritten:**
  - **NO-GO IN CLASS Z.** A Lean implication from Z1-Z4 (`N1_no_go`, `N2_no_go_D1`):
    - Z1: the contracted Bianchi identity (standard, not Lean);
    - Z2: matter conserved;
    - Z3: the K(Q) Noether identity, with D1's E_tau (sympy);
    - Z4: zero holder stress.
  - **Class P(A):** NO-GO.
  - **Class S:** COMPLETION EXISTS (graded), the mirror holder (`C1_mirror` is Lean bookkeeping; the field equations
    are sympy).
- **P18M:** entered as a candidate beside P18, not adopted. The postulate count stays 2. The health list H1-H4
  (switch, nonlinear no-ghost, well-posedness, boundary stress) must be passed before P18M can be tested.
- **SPINE2 (DeepSeek):** HCK1 finds its identity holds only for a lower-index current (V1); it is
  convention-dependent (V3, V4), and its hypothesis fails on the held state (V5). DRV1 cites no SPINE2 theorem, so
  no row changes.

## A21 (Carl's decision 2026-12-11; criteria `FROZEN_CRITERIA_A21.md`, origin ee1070d746)

Verdict: **no count or word changes** (26 / 1 / 1 / 2 / 1 / 3 OPEN, S18 OPEN; SPINE CLOSED NO, COMPLETE NO).
- BHS1 A10 narrows S18-chart's scope with a Lean no-go: the PG clock is black-hole-branch only.
- HCK1 A2 moves P18M's health from "none run" to H1 partial and H2 met for P = 0. P18M stays a candidate.

**Checks here.** All passed; the watchdog acted on DRV1's own PIDs only:
- `drv1_a21_axioms.out`: 13/13 BHS1H.A10 theorems on the standard axioms; peak RSS 5.73 GB, exit 0 (re-run, A21-D2).
- `drv1_a21_bhs1_mutate.out`: 2 errors, exit 1.
- `drv1_a21_hck1.out`: `HCK1_A2.lean` 12/12 on the standard axioms, 5.81 GB, exit 0.
- `drv1_a21_hck1_mutate.out`: 3 errors, exit 1.
- No sorry, axiom or native_decide in `BHS1/H/Bifurcation.lean` or `HCK1_A2.lean`.

**S18 and BHS1 A10 (criteria f73eb5d6ac, identical to 426bc1a8f8; result c341d77c4c).**
- **Reading 1: S18 OPEN.**
- **Reading 2:** S18-chart keeps A20's word (PROVED MODULO NAMED CLASSICAL THEOREM, Carroll (4.66)) on D6(UH) per
  fixed s. A10 adds no premise and removes none.
- **Sub-statement, PROVED, outside the counts** (Lambda = 0, M > 0; no cited premise):
  - Neither PG clock has a finite limit at the bifurcation sphere.
  - T_+ -> -infinity on the past horizon V = 0, and T_- -> +infinity on U = 0.
  - T_+ - T_- = 2 g(r) is not constant on region I.

  Recorded as BHS1's word: PG CLOCK: BLACK-HOLE BRANCH ONLY (no-go proved).
- **Scope of S18-chart, restated:**
  - Branch I ∪ II (s = +1) or I ∪ IV (s = -1). It cannot be continued to the bifurcation sphere or glued as a PG
    configuration.
  - The eternal extension with a different free-fall clock (Gaussian-normal / Novikov) is **NOT DONE IN LEAN**
    (K0 sympy and numerics to 7.5e-12; Wald §3.3, MTW §31.4). Missing: a Kruskal curvature engine, A5's reduction
    for a general chart, and the Gaussian-normal clock in Lean.
  - Lambda > 0 bifurcation: not attempted.
  - r = 0, the axis and f = 1: unchanged from A20.

**S12d and P18M with HCK1 A2 (criteria c95799a505; result 720f4fbfad).**
- **Reading 1: S12d OPEN.** Residual (a) is still sympy, and P18M is not adopted.
- **Reading 2:** A14's word does not apply.
- **P18M health, against A20's frozen H1-H4:**
  - **H1: CONSISTENT IN CLASS W; NOT TIED TO P14's L* (OPEN).** Class C is INCONSISTENT. Lean holds the layer
    algebra; J0-J3 are argument or sympy.
  - **H2: MET FOR P = 0 INSIDE THE SCREEN; R1 OPEN.**
    - Lean holds the Dirac chain of the finite-dimensional reduction.
    - The all-orders field-level identities are sympy.
    - GR's constraint algebra is cited.
  - **H3, H4: NOT RUN.**
- **P18M:** candidate, not adopted; the postulate count stays 2. Still needed before it can be tested against data:
  - a Psi that reproduces P14's L*, or a reason why the switch sits at L*;
  - R1;
  - H3;
  - H4.

## A22: consolidation and the closure checklist (Carl's decision 2026-12-11; criteria `FROZEN_CRITERIA_A22.md`, origin 057cb19f07)

**Verdict.** All four unapplied 2026-12-11 patches verify and are applied: SOB1 A7 and A8 (S2b), ELV1 A3 (S14b on
R^3), HCK1 A3 (P18M health). No count or word changes:

| word (A9) | count | rows |
|---|---|---|
| PROVED | 26 | |
| PROVED-DISCRETE | 1 | S10c-disc |
| COMPLETE-WITH-NUMERICS | 1 | S13d (P17) |
| POSTULATE | 2 | S12b (P14), S16 (P16) |
| FITTED | 1 | S17 (L*) |
| OPEN | 3 + 1 | S2b, S12d, S14b; S18 |

**SPINE CLOSED: NO** (S2b, S12d, S14b, S18 OPEN). **SPINE COMPLETE: NO.** A14's disclosed word stays on two
sub-statements only (S2b-box, Lieberman 1991; S18-chart, Carroll (4.66)), outside the counts; see the S18 flag below.

**Checks (DRV1 ran them; own-tree watchdog; LEAN_NUM_THREADS=2; peak 5.78 GB).**
- V0: each patch matches its lane's committed RESULT; lane files equal origin byte for byte.
- V1: `lake build SOB1.Exhaust`, `lake build ELV1.Morawetz4` exit 0 (replayed: up to date); each of the six module
  files recompiled from source with `lake env lean`: 0 errors, exit 0 (A22-D1). `HCK1_A3.lean` exit 0.
- V2: `drv1_a22_axioms.lean` 86/86 declarations (SOB1 A7 14, A8 8, ELV1 A3 64, every patch-named one included) and
  `HCK1_A3.lean` 10/10 depend only on [propext, Classical.choice, Quot.sound].
- V3: no `sorry`, `admit`, `axiom`, `native_decide` in `SOB1/Renorm`, `SOB1/Exhaust`, `ELV1/Wave4`, `Hardy3`,
  `Energy4`, `Morawetz4`, `HCK1_A3.lean`.
- V4: mutants fail: SOB1 A7 MMONO (exit 1), SOB1 A8 MMINTY (exit 1), ELV1 MM (exit 1), HCK1 A3 MUTATE (exit 1,
  4 errors). The SOB1 mutants are DRV1 copies with the import narrowed (A22-D3).
- Files: `drv1_a22_axioms.lean` / `.out`, `drv1_a22_build.out`, `drv1_a22_checks.out`, `drv1_a22_mut_sob1a7.lean`,
  `drv1_a22_mut_sob1a8.lean`.

**Applied.** Row texts above (S2b, S14b, S12d, S18) and the P18M block. Both readings:
- S2b: reading 1 OPEN; reading 2 does not apply on R^3 (Browder-Minty unread and three other open steps).
- S14b: reading 1 OPEN; reading 2 does not apply (`MorawetzIntegration` is a lane Prop, and it is the decay bound
  itself, A22-D2). ELV1's "stays PROVED (PARTIAL)" is the A1/A2 main-table word; A9's word is OPEN.
- S12d: reading 1 OPEN; reading 2 does not apply. P18M: candidate, not adopted.
- S18: unchanged; GCW1 recorded as information; HIL1's VarOK disclosure recorded as a flag, not graded (A22-D4).

### The closure checklist (A22, frozen format)

What stands between the spine and SPINE CLOSED: YES. Types: **(a)** missing proof; **(b)** missing Mathlib piece;
**(c)** named classical theorem not read at equation level (a fetch needs Carl's go); **(d)** postulate only data can
decide. P14 and P16 do not block CLOSED (A9 counts a postulate as closed as a postulate); their items say what would
move them.

**S2b (OPEN): existence of the AQUAL field on R^3, and C^1.**
1. (b) Form B's Orlicz-Sobolev space W on R^3 modulo constants, gauged by the spherical mean, as a reflexive Banach
   space; Orlicz-Sobolev spaces are not in Mathlib. [SOB1 A7]
2. (b) Spherical-harmonic expansion on S^2 and the radial reduction, needed for the source bound on W and for the
   3-D uniform bound. [SOB1 A7, A8]
3. (c) Browder-Minty, Zeidler, Nonlinear Functional Analysis II/B (1990), Thm 26.A: named as the Prop
   `BrowderMinty`, UNREAD. Only needed on the W route. [SOB1 A7]
4. (a) The 3-D uniform bound of the box exhaustion (the l = 0 model is proved), given item 2. [SOB1 A8]
5. (b) H^1(Q) without a boundary condition, the restriction map H^1_0(Q_n) -> H^1(Q_m), and multiplication by a
   smooth cutoff (the H^1_loc glue). [SOB1 A8]
6. (c) Rellich-Kondrachov on H^1(Q_m) (Evans, PDE 2nd ed., sec. 5.7 Thm 1, UNREAD), once item 5 exists; on H^1_0
   it is proved. [SOB1 A8]
7. (a) Pointwise deep-MOND decay (|u| <= K/r, flux difference <= K/r^3) of the limit, so that it lies in A6's
   uniqueness class `InClass`; the decay orders were chosen by heuristic (SOB1 D26). [SOB1 A6, A8]
8. (c) C^1 regularity: Lieberman 1991 Thm 1.7, carried as the Prop `LiebermanC1` (structure conditions proved);
   the DRV1 record has no equation-level reading of it. Needed locally on R^3 and on boxes. [SOB1 A3]
   Two routes: W route = 1, 2, 3, 7, 8; exhaustion route = 2, 4, 5, 6, 7, 8.

**S12d (OPEN): post-Newtonian sector of the covariant action.**
1. (b) The covariant variation of (A) is sympy (PNX1): Mathlib has no Lorentzian curvature of a general metric. BHS1
   and HIL1 build chart-level curvature expressions locally; a general-metric engine would close residual (a).
   [PNX1, BHS1, HIL1]
2. (a) The first variation of a radial Lagrangian nonlinear in the field (ELV1 covers k(r) L(psi') + j(r) psi only)
   (residual (b)). [ELV1]
3. (a) The linear system's fluxes varied in Lean, not read off plane waves (residual (c)). [DRV1 A1]
4. (c) zeta1, alpha3, the Nordtvedt and Mercury combinations taken from GR's literature PPN (cited, no
   equation-level locator on record) (residual (d)). [DRV1 A1]
5. (d) A clock held against a moving source (residual (e)): NO-GO for any zero-stress holder (HCK1 A1); closing it
   needs a postulate, the candidate P18M, whose adoption is a data question. Before data, P18M still needs:
   - (a) H1 for embedded sources (the W_g reader reads the Galaxy at the Sun's L*); [HCK1 A3]
   - (a) H3: the junction Kreiss-Lopatinskii condition, (A)'s own nonlinear estimate, the higher-derivative layer;
     [HCK1 A3]
   - (a) H4, constant branch: the embedded layer stress between the bound (fails 17.6x Mars) and the central estimate
     (passes); or the CTS1 branch, which passes; [HCK1 A3]
   - (c) GR's constraint algebra and Choquet-Bruhat's well-posedness, cited (H2, H3). [HCK1 A2, A3]
6. (a) The static held clock's Helmholtz mu_K^2 term in PPN form (residual (f)). [PNX1]

**S14b (OPEN): G8b's health beyond T^3.**
1. (c) The H^1_D form domain with the Poincare-Friedrichs inequality, carried as the Prop `FormDomain` (Necas 1967
   ch. 1, not read at equation level), for G8b's graded shell. [SOB1 A4]
2. (b) Kato's first representation theorem and the Friedrichs extension (closed semibounded forms, unbounded
   operators), and the trace / boundary machinery for the Neumann inner face. [DRV1 A10 text]
3. (a) The medium's pointwise-to-operator bound on the shell. [SOB1 A4]
4. (b) The quadratic action itself is KM1's sympy (Lorentzian second variation, same Mathlib gap as S12d item 1); KM1's
   reduction off Minkowski is C5 numerics. [KM1, ELV1 A3]
5. (a) R^3: the integrated local energy decay, `MorawetzIntegration` (integrate the proved identity over
   [0, T] x R^3 with b = 1/(r+R) not C^2 at 0, and bound the time-boundary terms by Hardy). [ELV1 A3]
6. (a) R^3: the weighted Hardy inequality for the degenerate galaxy medium (G -> 0 where grad Phi_0 -> 0). [ELV1 A3]
7. (a) R^3: Morawetz for the uniaxial host (linear change of variables) and the galaxy (variable-medium
   multiplier). [ELV1 A3]
8. (b) Finite propagation speed for K psi_tt = div(G grad psi) (now assumed through compact support). [ELV1 A3]
9. (a) Beyond PN (HLT1): the covariant full-metric quadratic action about P0 != 0, and nonlinear stability. [HLT1]

**S18 (OPEN): the black hole of (A).**
1. (a) Hilbert's variation proved in Lean on the chart (Carroll (4.66) was read at equation level in BHS1 A8; the
   remaining step is a proof, lane HIL1, criteria only). [BHS1 A7, A8; HIL1]
2. (a) FLAG: `VarOK` (BHS1 A7) may be the zero class (HIL1 disclosure, not verified by DRV1). If so, re-state the
   admissible variations as smooth (`ContDiff ℝ ∞`) with compact support and re-run the integrated stationarity
   (HIL1 target S); until then S18-chart's reading-2 word rests on a possibly vacuous integrated statement. [HIL1]
3. (a)+(b) The extension through the bifurcation sphere with another clock (Gaussian-normal / Novikov): a Kruskal
   curvature engine (b), A5's reduction for a general chart and the clock (a). [BHS1 A10]
4. (a) Lambda > 0 bifurcation spheres. [BHS1 A10]
5. (b) r = 0 and the axis: an atlas / manifold-level Lorentzian geometry (the chart's axis is a coordinate boundary).
   [BHS1 A9]
6. (a) Non-static clocks around the hole; the static hole inside a law zone (no regular solution in (A)). [BHS1 A1-A3]

**P14 (POSTULATE; L* FITTED).** Does not block CLOSED.
1. (d) Newton inside L*, the law outside: (A) does not derive it; HCK1 A3 proves P = 0 is not a state of (A)'s
   P-sector where A != 0, so P14 replaces the P-sector inside. L* is fitted (G1, G6). [BHS1 A1-A3, SKY1, HCK1 A3]
2. (a) P14's own statement for embedded systems: the radius form is ambiguous in the Galaxy (thousands of stars inside
   L* around the Sun). [HCK1 A3]

**P16 (POSTULATE; v*(0), R_3 fraction FITTED).** Does not block CLOSED.
1. (d) Rule 6's joint: (A) joins a held law zone to the Hubble-flow clock only at a free radius (BHS1 A2), not
   forced; v*(0) and the R_3 fraction are fitted by data (G10, G11). [BHS1 A2]

Beside CLOSED, for SPINE COMPLETE only: S10c-disc's continuum limit (Gamma-convergence of the lattice energy to
`SOB1.Box.aqual_existsUnique`) (a), and S13d's Boltzmann numerics (P17) (b).

Top-level items by type over the blocking rows (S2b, S12d, S14b, S18): (a) 2, 3, 5, 5; (b) 3, 1, 3, 2; (c) 3, 1,
1, 0; (d) 0, 1, 0, 0 (S18 item 3 counted under (a) and (b)). Only S12d item 5 waits on data, and only through a
postulate; every other blocking item is mathematics or Mathlib, or a reading of a named theorem that needs Carl's go.


## A23: two qwen_4_push lanes graded (Carl's decision 2026-12-12; criteria `FROZEN_CRITERIA_A23.md`)

C1 build from source (22 modules, empty scratch output, pinned toolchain): all exit 0, no error, no sorry. C2 axiom sweep:
235 theorems in the lane modules, every axiom set within {propext, Classical.choice, Quot.sound}. C3: the S2b energy is
form B's (`SOB1.Coef.Pf`). C4: scope as written in the S2b and S18 rows (A23). No count or word changes: 26 PROVED /
1 PROVED-DISCRETE / 1 COMPLETE-WITH-NUMERICS / 2 POSTULATE / 1 FITTED / 3 OPEN (S2b, S12d, S14b), S18 OPEN; SPINE CLOSED: NO.
Closure checklist (A22): S2b item "non-box domains" done for the minimiser; S18 item "Lambda > 0" done for the horizon structure only.


## A24: the disc solver's grid goes to the law (Carl's decision 2026-12-27; criteria `FROZEN_CRITERIA_A24.md`, origin 7aa36e9da2)

**Verdict.** Row S10c-disc: PROVED-DISCRETE -> **PROVED**, on lane GRD1's Lean proof. No other word and no gate word moves.

| word (A9) | count | rows |
|---|---|---|
| PROVED | 27 | S10c-disc is new here |
| PROVED-DISCRETE | 0 | |
| COMPLETE-WITH-NUMERICS | 1 | S13d (P17) |
| POSTULATE | 2 | S12b (P14), S16 (P16) |
| FITTED | 1 | S17 (L*) |
| OPEN | 3 + 1 | S2b, S12d, S14b; S18 |

**SPINE CLOSED: NO** (S2b, S12d, S14b, S18 OPEN). **SPINE COMPLETE: NO** (S13d's numerics too).

**In plain words.** The disc numbers of the scorecard come from a program that cuts space into rings and layers. A10 had proved that this
grid has exactly one answer and that the program solves the grid's equations. It was not proved that the grid's answer goes to the
law's answer when the cells shrink. Now it is.

**What the word rests on.** A11 fixed on 10 December what this row still needed: Gamma-convergence of the lattice energy to SOB1's
continuum functional, in Lean. GRD1 proves it for the solver's own lattice, to the law's energy on a cylinder written with SOB1's
coefficient. A9 also asks for a scope that is the whole of the step's use, and that is not met to the letter: the row lists seven
points that the theorem does not cover, and which of them have numbers beside them. The word is Carl's decision with those seven in
view of the reader, not a claim that they are proved.

**Checks (DRV1 ran them: `drv1_a24_checks.py`, all PASS).**
- V0: all 59 lane files equal origin; the Lean statements equal the copy committed before the proofs; the library modules used are
  built from their present sources (`drv1_a24_record.out`).
- V1: all 39 modules compiled from source into an empty folder, exit 0 (`drv1_a24_build.out`).
- V2: 21 declarations within [propext, Classical.choice, Quot.sound], among them GRD1's theorems for form B's own coefficient, whose
  flux is mu(abs(g)/a0) g/(4 pi G) with mu(x) = x/(1 + x) (`drv1_a24_axioms.lean`, `.out`).
- V3: no `sorry`, `admit`, `axiom`, `native_decide` in the code of the 40 files.
- V4: the five altered statements of `GRD1_MUTATE.lean` are refused.
- V5: the energy in the Lean file is the program's on all 473 grids of A10's graded solves, to 1.5e-14 (line 1e-12); the altered twin is
  off by 81 per cent (`drv1_a24_link.out`).
- V6: scope read from the Lean statements and from the program. It found a seventh point that the lane and its reader had not named
  (DEPARTURES A24-D2).

**Beside CLOSED.** A22's list named two things that stand between the spine and COMPLETE only. The first, this row's continuum limit, is
done. S13d's Boltzmann numerics (P17) remain.

**Not graded here.** Six patches written for this spine on 22 December have not been graded yet: `FEX1`, `FEX5`, `FEX6` (row S2b), `OPR2`
(S18), `OPR3` (S14b) and `OPR4` (S12d), all in `../../closure_2026_12_22/`.


## A25: the action's own field on all of space (2026-12-27; criteria `FROZEN_CRITERIA_A25.md`, origin 08de8c5219)

**Verdict.** Row S2b: OPEN -> **PROVED**, by A9's rules and the frozen criteria. No other word and no gate word moves.

| word (A9) | count | rows |
|---|---|---|
| PROVED | 28 | S2b is new here |
| PROVED-DISCRETE | 0 | |
| COMPLETE-WITH-NUMERICS | 1 | S13d (P17) |
| POSTULATE | 2 | S12b (P14), S16 (P16) |
| FITTED | 1 | S17 (L*) |
| OPEN | 2 + 1 | S12d, S14b; S18 |

**SPINE CLOSED: NO** (S12d, S14b, S18 OPEN). **SPINE COMPLETE: NO** (S13d's numerics too).

**In plain words.** The law of a galaxy at rest comes from an action, P1. So far it was proved that the action's equation is the law's
equation inside any bounded region, for a potential that somebody hands you. It was not proved that there is such a potential for a body
that sits alone in all of space, that there is only one, and that it is smooth enough for the pull to have a value at every point. Now it
is: a lone body has one field, and it is the action's.

**What was missing, and what A25 added.** Lanes FEX1, FEX5 and FEX6 (22 December) prove existence, uniqueness and a C^1 potential for the
law's EQUATION. Reading found that none of them mentions the ACTION, which is what this row is about. ELV1's tie between the two is for one
bounded region, for matter that is continuous up to its rim, and for a potential that is given. A25 proves the join in Lean
(`drv1_a25_join.lean`, 279 lines; the statements were committed alone before it was written):
- **J1.** On all of space, for matter that may jump, a C^1 potential is at rest for the action on every bounded open region if and only if
  it solves the law's equation. New in it: ELV1's first variation for matter with edges, and the change from ELV1's coordinates to
  Euclidean space.
- **J2.** For matter nowhere negative there is such a state with nothing else pulling from far away, and only one, up to a constant in the
  potential.
- **J3.** For smooth round matter, nowhere negative, its pull is row S4's nu(g_N/a0) g_N.
- **T1, T2.** Two altered statements are proved false: with the sign of the matter reversed the equation is another one, and without
  "nothing else pulls" even empty space has two states of rest.

**A22's checklist for this row.** Items 1 to 6 (function space, harmonics, Browder-Minty, box bound, glue, Rellich) were two roads to
existence. It is reached by a third, a minimiser on all of space (`astra_63_push/gravity/WholeSpace.lean`), so none of the six is needed.
Item 7: uniqueness holds among the fields that differ from a round lump's field of the same mass by a finite energy. SOB1's class
`InClass`, with its guessed fall-off, is not reached; proved about the fall-off is its leading order, without a rate (`FEX6.fluxFar_all`,
`FEX6.flatFarAway_all`). Item 8: C^1 on all of space, without Lieberman's theorem. On boxes C^1 is not proved;
inside the box it would follow from that theorem.

**Checks (DRV1 ran them: `drv1_a25_checks.py`, all PASS).**
- V0: all 74 files of the three lanes and the eleven gravity modules equal origin; the six Lean statement files and A25's own equal the
  copies committed before the proofs; the library modules used are built from their present sources (`drv1_a25_record.out`).
- V1: all 55 modules compiled from source into an empty folder, exit 0 (`drv1_a25_build.out`).
- V2: 30 declarations within [propext, Classical.choice, Quot.sound]. Eight theorems of the lanes have their frozen targets as types,
  for every law of this form and with no premise left (`drv1_a25_axioms.lean`, `.out`).
- V3: no `sorry`, `admit`, `axiom`, `native_decide` in the code of the 63 files.
- V4: the lanes' three MUTATE files are refused with four type mismatches each, A25's own with three.
- V5: J1, J2, J3 are proved as frozen, T1 and T2 proved false.
- V6: the tables cite the row, or a theorem of `ELV1.D3`, in five more places. G0 and G10 take from it that the static field equation is the
  action's. S10c-disc names it for what lies beyond its walls (its point 6, reworded). S14b cites wave theorems of `ELV1.D3` that take
  their medium as given, not this row. The matter of the graded galaxies, taken from the program itself (91 HUD galaxies and AGC 114905 in
  five variants each, 12 of SPARC, five models of the Milky Way), is bounded and nowhere negative down to 1e-6 kpc, and the program puts
  it only inside its cylinder (`drv1_a25_use.out`).
- V7: an independent reader, an AI agent that wrote none of this, found no error. The reader wrote both sides of J1 again in definitions of their
  own (`drv1_a25_reader.lean`): F as the integral of mu, the change of the action over all of space with no regions, the equation with 4 pi
  G written out. Lean accepts that their "at rest" is the frozen one and their equation is the frozen one (`Reader.rest_iff`,
  `Reader.eqn_iff`), so the units, the sign and the choice of regions come out right. `Reader.myJ1` is put together from these two and the
  frozen J1, and reuses helper lemmas of A25 and FEX6; it checks the statement and is not a second proof. The condition "nothing else pulls"
  was not restated, only argued. The reader asked for seven changes of wording in the row, looked at the corrected text again and asked for
  two more; all nine are made. Three theorems of theirs carry what the lanes prove about "fields of an isolated body" over to the action's
  state of rest: the far-away limit, the least energy, no C^2 potential. Their note on V6 was right as well (DEPARTURES A25-D1).

**What it does not say** is in the row, points 1 to 6. The first is the largest: this is form B's action for bodies at rest. Nothing here is
about motion, and nothing about the action on record since 26 December.

**Not graded here.** Three patches of 22 December are left: `OPR2` (S18), `OPR3` (S14b) and `OPR4` (S12d), in `../../closure_2026_12_22/`.

## A26: the black hole of action (A) (2026-12-27; criteria `FROZEN_CRITERIA_A26.md`, origin e09675f3a6, and `FROZEN_CRITERIA_A26B.md`, origin 79bb283797)

**Verdict.** Row S18 stays **OPEN**, by the frozen criteria. All of the sentence that was graded is proved, except its last clause, on light
rays, which is false as written. No word, no count and no gate word moves: the counts are A25's.

**SPINE CLOSED: NO** (S12d, S14b, S18 OPEN). **SPINE COMPLETE: NO** (S13d's numerics too).

**In plain words.** Which black holes does action (A) have? Those of ordinary gravity, whole, with the axis and the inside, and with the
theory's clock falling through them. With the extra field P at zero it has no other round ones that stay the same while the clock runs. Both
are now proved. The equations do not say how fast the clock falls. The graded sentence also said which light rays fall in, and for rays that
start close to the hole it said it wrongly.

**What was missing, and what A26 added.** Lane OPR2 (22 December) proved that the hole is a solution on all of space but the centre. For "is"
it proved only that no other flow v(r) on FLAT slices will do, and it said so. A26 lets the metric be free. Its statements were committed
alone before their proofs (`drv1_a26_statement.lean`, `drv1_a26b_statement.lean`; proofs in the two `_join` and two `_geometry` files):
- **J1, J2.** With the area radius as coordinate: the action is stationary if and only if G^rr = 1 - 2M/r - Lambda r^2/3 for one constant M
  and one constant E > 0 is left in the clock. For every E that is Schwarzschild-de Sitter, horizons included.
- **J3.** Every E > 0 occurs, wherever f < E^2.
- **J4, J5, J6.** With the area radius a free function: Schwarzschild-de Sitter again, or, for Lambda > 0, a space whose area radius is
  1/sqrt(Lambda) everywhere, and there is such a space.
- **J7.** None of these clocks has a universal horizon.
- **T1, T2, T3** are proved false: that the clock is forced, that another Lambda will do, and that there is no exception at all.

**Two frozen sentences, two mistakes.**
1. The first said that "the metric can be no other". The independent reader found the space of constant radius (Nariai's). J1 leaves it
   out, because it uses the radius as a coordinate; the criteria's notes said so, the sentence did not. A condition added to the sentence
   would have left that hole in "is". So a second freeze stated the stronger claim, J4 to J7, and a second sentence, before any proof of
   them, and ruled out a third. (The first sentence also promised horizons where there are none, for 9 Lambda M^2 > 1.)
2. The second said that "a light ray from outside falls in exactly if its impact parameter is below 3 sqrt 3 M". DRV1 saw the mistake when it
   read OPR2's P9 again for the checks. The reader, who had not been told, reported the same one: with M = 1, a ray sent inward from r = 2.5
   with b = 5.4 falls in, although 5.4 is above 5.196. In the reader's view "from far away, moving inward" does not only make a word clearer;
   it takes away cases in which the clause is false. So the rule holds, and the row stays OPEN.

**What would close it.** A proof in Lean of what light from far away does, a sentence that says it, frozen first, and a new grading. A row
without light would do as well, since no step of the spine uses light around the hole; A26 does not make that choice after the fact.

**A22's checklist for this row.** Item 1 (Hilbert's variation in Lean): met. Item 2 (the class of variations is more than zero): met, it is
smooth and at every point of the chart holds a variation that is not zero there (`OPR2.class_not_empty`). Items 3 and 4 (through the
bifurcation sphere with another clock): not met; no step of the spine uses that part. Item 5: the axis is in; r = 0 is not, the curvature
diverges there. Item 6 (clocks that are not static, the hole inside a law zone): not met, limits 2 and 6 of the row. A14's second word for
the sub-statement S18-chart is not used any more: it stood on a class of variations that holds only zero (`HIL1.varOK_trivial`).

**Checks (DRV1 ran them: `drv1_a26_checks.py`, all PASS).**
- V0: all 89 files of OPR2, HIL1, FEQ1 and BHW1 and the 73 modules on the import list equal origin. OPR2's statement file equals the
  text in its criteria; both statement files of A26 equal the copies committed before the proofs (`drv1_a26_record.out`).
- V1: all 73 modules compiled from source into an empty folder, exit 0 (`drv1_a26_build.out`).
- V2: 39 declarations within [propext, Classical.choice, Quot.sound] (`drv1_a26_axioms.lean`, `.out`).
- V3: no `sorry`, `admit`, `axiom`, `native_decide` in the code of 90 files.
- V4: OPR2's four altered files are refused and their four controls accepted; A26's own six altered statements are refused, each with a type
  mismatch.
- V5: the capstone, the clock theorem and J0 to J7 have the frozen statements as their types, T1 to T3 their negations
  (`drv1_a26_prove.out`).
- V6: one other row leans on this one. C3 takes from it that the surface gravity is Schwarzschild's, which J1 and J2 cover. The line on P18M's
  boundary says "(S18 OPEN)" for the join with a region where the law holds; that is limit 6 now, and row S12d carries it
  (`drv1_a26_use.out`).
- V7: an independent reader, an AI agent that wrote none of this. They compared the action in Lean with action (A) as QX17 prints it, term by
  term, with their own program on random fields: the two agree to 4e-25, and a wrong sign in any one term shows (`drv1_a26_reader/`). They wrote
  J1 again in their own definitions and proved in Lean that the two readings are the same (`A26Reader.readingsAgree`). They checked J4 to J7
  by hand and by computer algebra and found no way around J4. They found three false clauses, two in the first sentence and one in the
  second, and nineteen smaller points, all listed in DEPARTURES A26-D5.

**What it does not say** is in the row, limits 1 to 9.

**Not graded here.** Two patches of 22 December are left: `OPR3` (S14b) and `OPR4` (S12d), in `../../closure_2026_12_22/`.

## A27: the black hole once more, and what light does around it (2026-12-27; criteria `FROZEN_CRITERIA_A27.md`, origin ad7f8f3c40)

**Verdict.** Row S18 stays **OPEN**, by the frozen criteria. All that was to be proved is proved in Lean, what light does around the hole
included. But one clause of the graded sentence is false at one corner. It is about clocks, not about light. A27's rules allowed one sentence, and
by them **DRV1 will not propose this row again**. Counts unchanged (35 rows): 28 PROVED, 3 OPEN (S12d, S14b, S18). No gate word moves.

**SPINE CLOSED: NO. SPINE COMPLETE: NO.**

**In plain words.** The black hole of action (A) is that of ordinary gravity. What light does around it is proved now, for every ray. Light
from far away that is aimed closer to the centre than 3 sqrt 3 M (5.2 M) falls in and ends at the centre. Aimed wider, it turns outside
r = 3M and leaves for good. Aimed at exactly that distance, it comes ever closer to r = 3M and never gets there. Light that moves inward at
r = 3M or nearer always falls in. All of this is in textbooks and nothing new about nature. It is no evidence for or against the law of
galaxies, which drops out of this row (limit 8).

**The false clause.** The sentence says of Painleve-Gullstrand time that it "exists where f is at most 1". The flow of that clock crosses the radii
with (dr/dT)^2 = 1 - f. If M and Lambda have opposite signs, 1 - f goes through zero at the radius r0 with r0^3 = -6M/Lambda, with slope
Lambda r0. A square root has no derivative there, so there is no smooth clock at r0, though f is "at most 1". A27's second reader found
it. DRV1 checked it by hand and then proved it in Lean (`DRV1.A27.pgCorner`). What holds instead is proved too: on an open connected range of radii
that clock exists if and only if f is below 1 all over it, or space is flat (`pgExactly`).
- *Does it touch the hole?* No. For M > 0 and Lambda >= 0, f is below 1 at every radius (`holeBelowOne`). The clause fails only because the sentence
  speaks of "whatever M and Lambda are".
- *Why not mend the word and pass?* "At most 1" became "below 1, or flat space". That changes what is claimed, so it is no change that "only makes
  a word clearer". A26 had filed a false clause on clocks as a point of wording, and A27 had to correct that. The rule was written for this case.
- *Whose mistake was it?* DRV1's. The first reader had said that this clock exists only where f <= 1, and DRV1 put that in without looking at f = 1.

**What was missing after A26, and what A27 added.** A26's sentence on light was false for rays that start close to the hole, and Lean had no
more than the sign of (dr/ds)^2. This time a reader attacked the sentence and the statements before the freeze, three times. Then both were committed
alone, before any proof (`drv1_a27_statement.lean`). A light ray is a curve there: a null geodesic of the hole's own metric, on all of space but the
centre, in any plane, followed as far as it goes.
- **How it is proved.** A first-order equation with a smooth right side has one longest solution through each start, and that solution cannot
  end while it stays in a compact set away from the centre (`drv1_a27_flow.lean`). Along a geodesic the energy E, the angular momentum J and
  the square of the tangent stay the same, and for light r'^2 = E^2 - (1 - 2M/r) J^2/r^2 and r'' = J^2 (r - 3M)/r^4. All of that is derived from
  the geodesic equation with the metric's own Christoffel symbols (`drv1_a27_hole.lean`). What follows for r is in `drv1_a27_motion.lean`,
  and `drv1_a27_rays.lean` puts the three together.
- **R0 to R6.** Every start has a whole ray; what it does below, above and at 3 sqrt 3 M; that it comes inside the horizon if and only if it
  is below; what the impact parameter means; what happens close in.
- **R7 and C1** (`drv1_a27_clocks.lean`). Where light can circle, with the condition 9 M^2 Lambda < 1. Which smooth round clocks the hole
  allows, if and only if.
- **T4, T5** are proved false: the two false clauses of A26's second sentence, taken at their word.

**A second mistake of A26, corrected.** The row as A26 left it said that for a clock f is "below E^2" and that it falls "inward or outward". For
M > 0, Lambda > 0 and 9 M^2 Lambda < 1 there is one more. Its E^2 is the largest value of f; it stands still at the radius where f is largest, and
falls inward on one side of it and outward on the other. And the clause holds for round clocks only. A26's own reader had named the first point, and
A26 filed it as a point of wording (DEPARTURES A26-D5). It was more than that: the clause was false.

**Three sentences on this row have failed now**, two in A26 and one here, each at a corner that a reader found after the freeze. The row's new text is
mended at every point the reader named. In that form it has not been graded, and its word is OPEN.

**Checks (DRV1 ran them: `drv1_a27_checks.py`, V0 to V6 all PASS).**
- V0: all 89 files of OPR2, HIL1, FEQ1 and BHW1, the 73 modules on the import list and the 23 files of A26 equal origin. The three statement files
  and A27's criteria equal the copies committed before the proofs, and that commit holds no proof (`drv1_a27_record.out`).
- V1: all 73 modules compiled again from source into an empty folder, exit 0; then the 15 files of A26, A27 and the reader on top (`drv1_a27_build.out`).
- V2: 27 declarations within [propext, Classical.choice, Quot.sound] (`drv1_a27_axioms.lean`, `.out`; A26's 39 again).
- V3: no `sorry`, `admit`, `axiom`, `native_decide` in the code of 100 files.
- V4: A27's six altered statements are refused, each with a type mismatch; A26's six and OPR2's four again, OPR2's four controls accepted.
- V5: R0 to R7 and C1 have the frozen statements as their types, T4 and T5 their negations, with no premise. For the older half Lean prints
  what it printed in A26, letter by letter (`drv1_a27_prove.out`).
- V6: one other row leans on this one. C3 takes from it that the surface gravity is Schwarzschild's, which part (a) of the row covers. The line on
  P18M's boundary that says "(S18 OPEN)" means the join with a region where the law holds. That is not in the row (limit 6), and row S12d
  carries it (`drv1_a27_use.out`).
- **V7, the second reader, an AI agent that wrote none of this: the false clause above. It decides the word.** On light they found nothing wrong. (a) Their own
  program followed 140 rays from far away (80 aimed below the edge fell in, 60 above it turned outside 3M), 6 at the edge and 120 close in,
  and tried 20,000 cases for circling light and as many draws for the clocks: no mismatch (`drv1_a27_reader/`). (b) They wrote R1 to R3 again in their own
  definitions and proved in Lean that the two readings say the same, and that "from far away" as defined is the same as coming from infinity
  (`drv1_a27_reader.lean`). (c) On the rest of the row they found one more false clause, two gaps and four points of wording
  (DEPARTURES A27-D3).

**What it does not say** is in the row, limits 1 to 9.

**What is left of the spine.** S12d (the join of the galaxy's law with the Solar System), S14b (stability) and S18. The patches of 22 December for the first
two, `OPR4` and `OPR3` in `../../closure_2026_12_22/`, are not graded; both propose OPEN themselves.
