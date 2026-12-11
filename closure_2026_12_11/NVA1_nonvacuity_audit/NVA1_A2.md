# NVA1 — part A2 (55 names): non-vacuity table

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Lean file: `NVA1_A2.lean` (namespace `NVA1.A2`), compiled against the record's modules: exit 0, no errors.
`#print axioms` on all 76 declarations of the file: every one `[propext, Classical.choice, Quot.sound]`.
No `sorry`, `admit`, `axiom`, `native_decide`, no `maxHeartbeats` option.
Twin: `twins/NVA1_A2_T.lean` (copy of `nontriv_testU` with the bump replaced by the zero function) FAILS to compile:
`NVA1_A2_T.lean:17:2: error: unsolved goals case refine_2 ⊢ False` (the zero function is admissible, so only the
non-zero clause fails, as intended).

Paths: `DRV1/X.lean` means `fable_independent_2026/lean_2026/DRV1/X.lean`. Witness names are in `NVA1.A2`.

| # | name in list | declaration (file:line) | kind | hypotheses (short) | verdict | Lean witness / proof | note |
|---|---|---|---|---|---|---|---|
| 1 | BP.bipotential_EL | DRV1/BiPotential.lean:254 (`DRV1.BP.bipotential_EL`) | theorem (iff) | G, a0 != 0; Q with continuous Q'; U open bounded; rho continuous on closure U; Phi, psi C^1; V open, U in V; pdi psi, psiFlux C^1 on V | WITNESSED | `w_bipotential_EL` (n = 2, U = unit ball, V = univ, Q = id, Q' = 1, rho = 1, Phi = y1, psi = y0); `nontriv_testU` (the test class `IsTestU` inside `StatPhi`/`StatPsi` holds a non-zero C^1 bump) | Phi, psi linear, non-constant |
| 2 | BP.qumond_EL | DRV1/BiPotential.lean:306 | theorem (iff) | as 1 with Q = Qe eps, eps > 0, and eps <= gsq psi/a0^2 on V; qumondFlux C^1 on V | WITNESSED | `w_qumond_EL` (eps = a0 = 1, psi = y0 so gsq psi = 1 on V = univ: `gsq_proj0`); `nontriv_testU` | region condition met on all of V |
| 3 | BP.spherical_qumond_law | DRV1/BiPotential.lean:350 | theorem | a0 > 0; d/dr[r^2 (g - nu g_N)] = 0 for r > 0; regular at 0; g_N > 0 | WITNESSED | `w_spherical_qumond_law` (g_N = 1/r^2, g = nu(g_N) g_N, a0 = 1) | point-mass profiles, not constant |
| 4 | BP.x | DRV1/BiPotential.lean:26 (`namespace DRV1.BP`) | naming convention (namespace), not a declaration | none | NO HYPOTHESES | - | the spine's prefix rule (SPINE.md line 80) |
| 5 | Background.dust | DRV1/Spine.lean:220 | theorem over structure `Background` (Spine.lean:196) | B : Background G H0 X | WITNESSED | `bgStatic` (a = 1, H = 0, n = 1, rho_L = -(1 + X)), `nontriv_bgStatic` (n 0 = 1), `w_bg_dust` | FINDING: `empty_bg_matter_lambda` — no member with n(0) > 0, 1 + X > 0, rho_L >= 0 (see below). The class is not trivial (bgStatic holds matter), so the word is WITNESSED; the members with matter are unphysical (rho_L < 0 needed) |
| 6 | Background.exists_bg | DRV1/Spine.lean:235 | theorem (Nonempty) | G > 0, rho_L > 0 | PARAMETERS ONLY | `w_bg_exists` (G = H0 = 1, X = 5.41, rho_L = 1) | the record's member is de Sitter with n = 0 (no matter) |
| 7 | Background.expansion | DRV1/Spine.lean:227 | theorem over `Background` | G > 0, H0 > 0, B | WITNESSED | `w_bg_expansion` on `bgStatic 1 1 5.41` | FINDING as row 5: the S13c content (1 + X) Omega_b a^-3 + Omega_L with Omega_b > 0, Omega_L >= 0 has no member in the class (`empty_bg_matter_lambda`) |
| 8 | Background.x | DRV1/Spine.lean:196 (structure), :215 (namespace) | naming convention; structure `Background` with Prop fields | - | WITNESSED | `bgStatic` (matter, static), record `Background.exists_bg` (de Sitter, n = 0) | see rows 5, 7 |
| 9 | Disc.const_of_same_deriv | DRV1/Disc.lean:30 | theorem | u' = D, v' = D everywhere | WITNESSED | `w_const_of_same_deriv` (u = t^2, v = t^2 + 1, D = 2t) | non-constant |
| 10 | Disc.cylinder_exact | DRV1/Disc.lean:49 | theorem | (R g)' = D and (R lawField(g_N))' = D everywhere | WITNESSED | `w_cylinder_exact` (g = t, g_N = `gNinv` t = t abs t/(1 + abs t), D = 2R; `lawField_inv`: the law maps g_N to g exactly) | `nontriv_gNinv` |
| 11 | Disc.phantom_density3 | DRV1/Disc.lean:77 | theorem | G > 0, two real equalities | PARAMETERS ONLY | `w_phantom_density3` | - |
| 12 | Disc.phantom_identity3 | DRV1/Disc.lean:61 | theorem | six functions with derivatives at 0, n_i(0) = n0 | WITNESSED | `w_phantom_identity3` (n_i = 1 + i t, f = t^2 + t, t, 3t) | non-constant |
| 13 | Disc.phantom_negative_iff | DRV1/Disc.lean:85 | theorem (iff) | G > 0, nuD < 0 | PARAMETERS ONLY | `w_phantom_negative_iff` | statement hard-codes the vacuum (rho = 0, nu - 1 multiplied by 0) |
| 14 | Disc.qumond_projection | DRV1/Disc.lean:100 | theorem | K closed subspace with orthogonal projection; g in K; u - g orthogonal to K | WITNESSED | `w_qumond_projection` (E = R^2, K = span e0, u = e0 + e1, g = e0; `perp_e1`); `nontriv_qumond_projection` (curl part e1 != 0) | - |
| 15 | Disc.slab_exact | DRV1/Disc.lean:40 | theorem | g' = D, (lawField(g_N))' = D everywhere; g(0) = g_N(0) = 0 | WITNESSED | `w_slab_exact` (g = t, g_N = `gNinv`, D = 1) | lawField(g_N) must be differentiable at 0, where nu blows up; `gNinv` meets it exactly |
| 16 | Hierarchy.cold_moments_frozen | DRV1/Hierarchy.lean:36 | theorem | none | NO HYPOTHESES | - | true because `vClock` is defined as 0 |
| 17 | Hierarchy.cold_moments_stay_zero | DRV1/Hierarchy.lean:41 | theorem | moment l obeys the frozen hierarchy; M 0 l = 0 | WITNESSED | `w_cold_moments_stay_zero` (`hierM t n = (n - 2) t`, l = 2, l_max = 5); `nontriv_hierM` (moment 3 moves) | moment l is zero by design (the conclusion); the trajectory is not |
| 18 | Hierarchy.cold_reduction | DRV1/Hierarchy.lean:52 | theorem | none | NO HYPOTHESES | - | - |
| 19 | Lensing.conformal_cancel | DRV1/Lensing.lean:40 | theorem | none | NO HYPOTHESES | - | algebra |
| 20 | Lensing.conformal_linear | DRV1/Lensing.lean:34 | theorem | none | NO HYPOTHESES | - | algebra |
| 21 | Lensing.lensing_accel_is_law | DRV1/Lensing.lean:24 | theorem | two real equalities | PARAMETERS ONLY | `w_lensing_accel_is_law` | P-lensing premise is prose, not a Lean hypothesis (record says NOT FORMALIZED) |
| 22 | Lensing.lensing_equals_dynamics | DRV1/Lensing.lean:21 | theorem | Phi = Psi | PARAMETERS ONLY | `w_lensing_equals_dynamics` | - |
| 23 | Lensing.lensing_mass | DRV1/Lensing.lean:28 | theorem | G > 0, r > 0 | PARAMETERS ONLY | `w_lensing_mass` | - |
| 24 | Lensing.null_cone_conformal | DRV1/Lensing.lean:43 | theorem (iff) | Omega != 0 | PARAMETERS ONLY | `w_null_cone_conformal` | - |
| 25 | P14Screen.excess_outside | DRV1/Rules.lean:39 | theorem | S : P14Screen; a0, g_N > 0; L* <= r | WITNESSED | `screen1` (L* = 1), `w_P14_excess_outside` | record models: FPC1.lean:293 `screen`, CHAIN_CLOSE/Master.lean:85 |
| 26 | P14Screen.jump | DRV1/Rules.lean:44 | theorem | S; a0, g_N > 0 | WITNESSED | `w_P14_jump` | - |
| 27 | P14Screen.law_outside | DRV1/Rules.lean:36 | theorem | S; L* <= r | WITNESSED | `w_P14_law_outside` | - |
| 28 | P14Screen.newton_inside | DRV1/Rules.lean:33 | theorem | S; r < L* | WITNESSED | `w_P14_newton_inside` | - |
| 29 | P14Screen.x | DRV1/Rules.lean:24 | structure (Type, one Prop field L* > 0) | - | WITNESSED | `screen1` | modelled also in the record (row 25) |
| 30 | P16Joint.continuous_at_R3 | DRV1/Rules.lean:89 | theorem | J : P16Joint; M_ph continuous at R_3 | WITNESSED | `joint1`, `w_P16_continuous_at_R3` (M_ph = r) | - |
| 31 | P16Joint.join | DRV1/Rules.lean:85 | theorem | J | WITNESSED | `w_P16_join` | - |
| 32 | P16Joint.lensing_inside | DRV1/Rules.lean:151 | theorem | J; r <= R_3 | WITNESSED | `w_P16_lensing_inside` (r = 1/2) | statement is the algebra M + (nu - 1) M = nu M under `if True` |
| 33 | P16Joint.monotone_slow | DRV1/Rules.lean:113 | theorem | J; M_ph monotone; M_ph(R_3) <= X M_b | WITNESSED | `w_P16_monotone_slow` (M_ph = r, X M_b = 2) | - |
| 34 | P16Joint.total_fast | DRV1/Rules.lean:147 | theorem | J | WITNESSED | `w_P16_total_fast` | - |
| 35 | P16Joint.total_slow | DRV1/Rules.lean:136 | theorem | J | WITNESSED | `w_P16_total_slow` | - |
| 36 | P16Joint.vstar_falls | DRV1/Rules.lean:157 | theorem | J; v*(0), H0 > 0; 0 < H(z1) <= H(z2) | WITNESSED | `w_P16_vstar_falls` (H(z) = 1 + z^2, z1 = 0, z2 = 1) | - |
| 37 | P16Joint.x | DRV1/Rules.lean:58 | structure (Type with Prop fields) | - | WITNESSED | `joint1` (S r = 1 - exp(-max r 0), H(z) = 1 + z^2), `nontriv_joint1` (S not constant) | record model: FPC1_A5.lean:514 `jointInst` (same S, constant H) |
| 38 | Phantom.nuB_gt_ynuDeriv | DRV1/Phantom.lean:36 | theorem | y > 0 | PARAMETERS ONLY | `w_nuB_gt_ynuDeriv` | - |
| 39 | Phantom.phantom_density | DRV1/Phantom.lean:55 | theorem | G, a0, r > 0; M' = 4 pi r^2 rho at r; M(r) > 0 | WITNESSED | `w_phantom_density` (M = s^3, rho = 3/(4 pi), r = 1) | uniform sphere |
| 40 | Phantom.phantom_density_nonneg | DRV1/Phantom.lean:98 | theorem | G, a0, r, y > 0, rho >= 0 | PARAMETERS ONLY | `w_phantom_density_nonneg` | - |
| 41 | Phantom.phantom_point | DRV1/Phantom.lean:29 | theorem | none | NO HYPOTHESES | - | - |
| 42 | Phantom.phantom_point_nonneg | DRV1/Phantom.lean:32 | theorem | y > 0, M >= 0 | PARAMETERS ONLY | `w_phantom_point_nonneg` | - |
| 43 | Solar.alpha1_clock | DRV1/Solar.lean:40 | theorem | K_B != 0 | PARAMETERS ONLY | `w_alpha1_clock` | Foster-Jacobson formulas are a prose premise (NOT FORMALIZED, record says so) |
| 44 | Solar.alpha2_clock | DRV1/Solar.lean:45 | theorem | K_B, c2, 2 - c14 != 0 | PARAMETERS ONLY | `w_alpha2_clock` | - |
| 45 | Solar.alpha2_zero_locus | DRV1/Solar.lean:55 | theorem (iff) | c14, c2, 2 - c14 != 0 | PARAMETERS ONLY | `w_alpha2_zero_locus` (c14 = 1/3, c2 = 1 lies on the locus) | locus non-empty |
| 46 | Solar.cT_clock | DRV1/Solar.lean:69 | theorem | none | NO HYPOTHESES | - | - |
| 47 | Solar.newton_relative | DRV1/Solar.lean:20 | theorem | a0, g_N > 0 | PARAMETERS ONLY | `w_newton_relative` | - |
| 48 | Solar.screened_inside | DRV1/Solar.lean:28 | theorem | r < L* | PARAMETERS ONLY | `w_screened_inside` | - |
| 49 | Solar.screened_outside | DRV1/Solar.lean:31 | theorem | L* <= r | PARAMETERS ONLY | `w_screened_outside` | - |
| 50 | Split.Phi0_log_growth | DRV1/Split.lean:89 | theorem | A, B > 0 | PARAMETERS ONLY | `w_Phi0_log_growth` | - |
| 51 | Split.gN_multipole | DRV1/Split.lean:352 | theorem | rho continuous; tsupport rho in closed R-ball; centre of mass 0; 2R <= abs x | WITNESSED | `rhoB` (rho = max 0 (1 - abs y)), `rhoB_cont`, `rhoB_supp`, `rhoB_com` (centre of mass 0 by the reflection y -> -y), `nontriv_rhoB` (integral rho > 0), `x2` (abs x = 2), `w_gN_multipole` | - |
| 52 | Split.growth_class_unique | DRV1/Split.lean:446 | theorem | u, v C^2; equal lap3; u - v -> 0 at infinity | WITNESSED | `w_growth_class_unique` (u = v = abs x^2) | the conclusion u = v makes u = v by design; the witness is non-constant |
| 53 | Split.monopole_gradient | DRV1/Split.lean:146 | theorem | G M > 0, a0 > 0, x != 0 in E3 | WITNESSED | `w_monopole_gradient` (`xe` = e0, `xe_ne`) | - |
| 54 | Split.phantomV_lip | DRV1/Split.lean:165 | theorem | a0 > 0, g != 0 in E3 | WITNESSED | `w_phantomV_lip` (g = e0, h = 2 e0) | - |
| 55 | Split.phantom_remainder_decay | DRV1/Split.lean:411 | theorem | as 51, a0 > 0, G integral rho > 0 | WITNESSED | `w_phantom_remainder_decay` (`rhoB`, `nontriv_rhoB`, `x2`) | - |

## Counts

- NO HYPOTHESES: 7 (rows 4, 16, 18, 19, 20, 41, 46)
- PARAMETERS ONLY: 17
- WITNESSED: 31
- DEGENERATE: 0
- EMPTY: 0
- CONDITIONAL ON AN OPEN ITEM: 0
- NOT DECIDED: 0
- ROW TEXT TO CHECK flags: 0 (no conditional entry). See the Background finding below for the lead's reading of
  spine rows S1, S13a, S13c.

## Finding: the Background class holds no member with matter and rho_L >= 0

`DRV1.Background G H0 X` (Spine.lean:196) asks `a_pos : ∀ t, 0 < a t` for every real t, with
`friedmann : H^2 = (8 pi G/3)(n + X n + rho_L)`, `hubble : H = a'/a`, a conserved n, and a(0) = 1. Proved in Lean:

`NVA1.A2.empty_bg_matter_lambda : (B : Background G H0 X) → 0 < G → 0 < 1 + X → 0 < B.n 0 → 0 ≤ B.ρL → False`.

Route: with n = n(0)/a^3 (`Background.dust`), (a')^2 a >= c = (8 pi G/3)(1 + X) n(0) > 0, so a' never vanishes;
by Darboux a' keeps one sign; if a' > 0 then on [-T, 0] (T = 1 + 1/c) a <= 1 and the mean value theorem gives
(a')^2 < 1/T^2 <= c at some point, contradicting (a')^2 >= (a')^2 a >= c; symmetric on [0, T] if a' < 0. In words:
the Big Bang (a -> 0 at finite past time) is excluded by the structure, so every matter-containing Friedmann solution
with rho_L >= 0 is outside the class.

What is in the class: the record's de Sitter member (`Background.exists_bg`: n = 0, no matter) and, new here,
`bgStatic` (a = 1, H = 0, n = 1, rho_L = -(1 + X) < 0; admitted because the structure has no acceleration equation).
So `Background.dust` and `Background.expansion` are not vacuous as stated (WITNESSED), but no member realises the
physical reading of S13c (H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L with Omega_b > 0, Omega_L >= 0), and the S1
consistency witness `Background.exists_bg` carries no matter. Not decided here: whether members with n(0) > 0,
1 + X > 0, rho_L < 0 are all static (the expected answer from the sin^2 solutions); not needed for the table.
A repair would restrict t to an interval (0, infinity) or ask a > 0 only on a time domain; this lane changes nothing.

## SC2: Prop-valued structures and Prop definitions used as hypotheses

- `ELV1.D3.IsTestU` (ELV1/Domain3.lean:39, `def … : Prop`: C^1, compact support, tsupport in U): enters BP rows 1, 2
  through `StatPhi` / `StatPsi` (BiPotential.lean:198, :202, `def … : Prop`, which appear in the conclusions).
  Non-zero model: `nontriv_testU` (ContDiffBump at 0, radii 1/4, 1/2, inside the unit ball; value 1 at 0). The class
  asks C^1, not the analytic level, so the A7 defect does not recur here.
- `DRV1.P14Screen` (Rules.lean:24; Type with Prop field `Lstar_pos`): model `screen1`; record models FPC1.lean:293,
  CHAIN_CLOSE/Master.lean:85, FPC1_A2.lean:504.
- `DRV1.P16Joint` (Rules.lean:58; Type with Prop fields S_mono, S_cont, S_zero, S_lt, S_lim, R3_pos): model `joint1`;
  record model FPC1_A5.lean:514 `jointInst`.
- `DRV1.Background` (Spine.lean:196; Type with Prop fields): models `Background.exists_bg` (record, n = 0) and
  `bgStatic` (new, n = 1); see the finding.
- Mathlib classes / props only otherwise (`HasOrthogonalProjection` for a finite-dimensional span: instance;
  `ContDiff`, `ContDiffOn`, `HasDerivAt`, `Tendsto`, `Monotone`, `ContinuousAt`).
- No use of the top of the smoothness scale (`ContDiff ℝ ⊤` or `ω`) in any hypothesis of the 55 names (C^1 and C^2
  only).

## SC3: hypotheses restricting a point to a record-defined set

- BP rows 1, 2: U open bounded inside V open; witness U = unit ball (non-empty), V = univ. Row 2's region
  `∀ x ∈ V, eps <= gsq psi x / a0^2`: met on all of V = univ (`gsq_proj0`).
- Split rows 51, 55: tsupport rho in closedBall 0 R and the exterior point 2R <= norm x: `rhoB_supp`, `x2_norm`.
- Split rows 53, 54: x != 0, g != 0 in E3: `xe_ne`.
- Rules / Solar: r < L*, L* <= r, r <= R_3: explicit points in the witnesses.

## Files read (working tree; the lead checks them against origin)

fable_independent_2026/lean_2026/DRV1/Rules.lean, Phantom.lean, Lensing.lean, Solar.lean, Hierarchy.lean,
Disc.lean, Split.lean (lines 1-170, 340-455), Spine.lean (lines 190-258 and the declaration outline),
BiPotential.lean (lines 1-60, 195-368); ELV1/Domain3.lean (lines 1-60, 170-230), ELV1/Variation3.lean (lines 30-45),
ELV1/FormB3.lean (lines 155-160); DRV1/Law.lean and DRV1/Newton.lean (declaration outlines, Newton lines 40-52);
closure_2026_12_10/FPC1_first_principles_chain/FPC1_A5.lean (lines 500-545); closure_2026_12_10/DRV1_derivation_spine/
SPINE.md (grep only); this lane's FROZEN_CRITERIA.md and NVA1_INPUT_LIST.txt. Byte identity with origin was not
checked by this part (no version-control commands were run).
