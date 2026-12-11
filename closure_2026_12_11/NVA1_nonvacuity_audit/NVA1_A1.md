# NVA1 part A1: prefixes Law, Newton, Scale, FormB, StaticSphere, Field (72 names)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` (this folder). Lean file: `NVA1_A1.lean` (namespace `NVA1.A1`), compiled against the
record's modules with exit 0; `#print axioms` on all 87 of its declarations gives `[propext, Classical.choice,
Quot.sound]`; no `sorry`, `admit`, `axiom`, `native_decide`, no heartbeat option. Twin: `twins/NVA1_A1_T.lean` (exit 1, as
required). Numeric instances are placeholders (1, 1/2, 7/10, 541/100), not footing values.

Paths: `DRV1/X.lean` means `fable_independent_2026/lean_2026/DRV1/X.lean`; every declaration below is in namespace
`DRV1` (FormB.* in `DRV1.FormB`, StaticSphere.* in `DRV1.StaticSphere`). Witness names are in `NVA1.A1`.

Witnesses for classes of functions:
- `sphere1` (built by `sphereOfMass`, a general constructor: every positive mass profile M with M' = 4 pi r^2 rho,
  rho >= 0, and g given by the law is a `StaticSphere`): G = a0 = 1, M(r) = 1 + pi r^4, rho(r) = r. Not trivial:
  `sphere1_rho_ne_zero`, `sphere1_rho_nonconst`, `sphere1_g_pos`. The record's `StaticSphere.pointMass` has rho = 0
  (a point mass by design); `sphere1` shows the structure also holds a system with non-zero, non-constant density.
- `bump` (Mathlib `ContDiffBump` at the origin of R^3, radii 1 and 2): C^2 (indeed smooth) with compact support,
  `bump_zero` (= 1 at the origin), `bump_ne_zero`. The Newton theorems ask `ContDiff ℝ 2` (a finite order), so compact
  support is not rigid there; `w_newton_poisson_nontrivial` shows lap3 of the potential is 4 pi != 0 at the origin.
- `P0`: an explicit `FormB` (the same numbers as the record's `FormB.consistent`).

| # | name in list | declaration (file:line) | kind | hypotheses (short) | verdict | Lean witness / proof | note |
|---|---|---|---|---|---|---|---|
| 1 | Field.gauss_flux_deriv | DRV1/Field.lean:26 | theorem | r0 != 0; gN = G M/r^2 (functions); M' = 4 pi r0^2 rho at r0 | WITNESSED | `w_gauss_flux_deriv` (sphere1, r0 = 1) | M non-constant |
| 2 | Field.gauss_form | DRV1/Field.lean:37 | theorem | P-EL, P-matter, M', P-regularity over functions g, gN, M, rho | WITNESSED | `w_gauss_form` (sphere1) | rho = r, not zero or constant |
| 3 | Field.spherical_law | DRV1/Field.lean:73 | theorem | a0 > 0; as row 2; g > 0, gN > 0 | WITNESSED | `w_spherical_law` (sphere1) | |
| 4 | Field.spherical_law_rule4 | DRV1/Field.lean:86 | theorem | a0 > 0; as row 2; g > 0 | WITNESSED | `w_spherical_law_rule4` (sphere1) | |
| 5 | FormB.Lstar | DRV1/Spine.lean:48 | structure field (data, ℝ) of `FormB` | - | not a theorem | `w_FormB_Lstar` (P0.Lstar > 0); FormB modelled by `FormB.consistent` and `P0` | POSTULATE-FITTED field |
| 6 | FormB.a0_alt_value | DRV1/Spine.lean:66 | theorem | P : FormB | WITNESSED | `w_FormB_a0_alt_value` (P0) | |
| 7 | FormB.a0_canonical_value | DRV1/Spine.lean:70 | theorem | P : FormB | WITNESSED | `w_FormB_a0_canonical_value` (P0) | |
| 8 | FormB.a0_lambda_value | DRV1/Spine.lean:78 | theorem | P : FormB; Lambda >= 0 | WITNESSED | `w_FormB_a0_lambda_value` (P0, Lambda = 1) | |
| 9 | FormB.btfr_limit | DRV1/Spine.lean:83 | theorem | P : FormB; footing; M > 0 | WITNESSED | `w_FormB_btfr_limit` (P0, both footings, M = 1) | |
| 10 | FormB.consistent | DRV1/Spine.lean:93 | theorem | none | NO HYPOTHESES | `w_FormB_consistent` | is itself the model of FormB |
| 11 | FormB.footings_ratio | DRV1/Spine.lean:74 | theorem | P : FormB | WITNESSED | `w_FormB_footings_ratio` (P0) | |
| 12 | FormB.hot_baryon_fraction | DRV1/Spine.lean:89 | theorem | P : FormB; Mb > 0 | WITNESSED | `w_FormB_hot_baryon_fraction` (P0, Mb = 1) | |
| 13 | FormB.x | SPINE.md line 82 (notation) | not a declaration: the spine's notation "`FormB.x` is `DRV1.FormB.x`" | - | not a theorem | - | extraction artefact of the spine's notation line |
| 14 | Law.F_hasDeriv | DRV1/Law.lean:50 | theorem | s > 0 | PARAMETERS ONLY | `w_F_hasDeriv` (s = 1) | |
| 15 | Law.F_prime_pos | DRV1/Law.lean:245 | theorem | s > 0 | PARAMETERS ONLY | `w_F_prime_pos` | |
| 16 | Law.deep_form | DRV1/Law.lean:236 | theorem | a0, gN > 0 | PARAMETERS ONLY | `w_deep_form` | |
| 17 | Law.ellipticity | DRV1/Law.lean:249 | theorem | x > 0 | PARAMETERS ONLY | `w_ellipticity` | |
| 18 | Law.flux_from_F | DRV1/Law.lean:72 | theorem | G, a0, g > 0 | PARAMETERS ONLY | `w_flux_from_F` | |
| 19 | Law.gauss_iff_law | DRV1/Law.lean:167 | theorem | a0, g > 0 | PARAMETERS ONLY | `w_gauss_iff_law` | |
| 20 | Law.law_iff_nu | DRV1/Law.lean:148 | theorem | a0, g, gN > 0 | PARAMETERS ONLY | `w_law_iff_nu` | |
| 21 | Law.muB_eq_Fprime | DRV1/Law.lean:67 | theorem | x > 0 | PARAMETERS ONLY | `w_muB_eq_Fprime` | |
| 22 | Law.muB_inv_iff | DRV1/Law.lean:102 | theorem | x, y > 0 | PARAMETERS ONLY | `w_muB_inv_iff` | |
| 23 | Law.newton_excess | DRV1/Law.lean:201 | theorem | a0, gN > 0 | PARAMETERS ONLY | `w_newton_excess` | |
| 24 | Law.nuB_deep | DRV1/Law.lean:222 | theorem | none | NO HYPOTHESES | `w_nuB_deep` | |
| 25 | Law.nuB_deriv_neg | DRV1/Law.lean:308 | theorem | y > 0 | PARAMETERS ONLY | `w_nuB_deriv_neg` | |
| 26 | Law.nuB_ge_one | DRV1/Law.lean:175 | theorem | y > 0 | PARAMETERS ONLY | `w_nuB_ge_one` | |
| 27 | Law.nuB_hasDeriv | DRV1/Law.lean:296 | theorem | y > 0 | PARAMETERS ONLY | `w_nuB_hasDeriv` | |
| 28 | Law.nuB_mul_sqrt | DRV1/Law.lean:213 | theorem | y > 0 | PARAMETERS ONLY | `w_nuB_mul_sqrt` | |
| 29 | Law.nuB_newton | DRV1/Law.lean:192 | theorem | none | NO HYPOTHESES | `w_nuB_newton` | |
| 30 | Law.nuB_newton_bound | DRV1/Law.lean:184 | theorem | y > 0 | PARAMETERS ONLY | `w_nuB_newton_bound` | |
| 31 | Law.nuB_root | DRV1/Law.lean:127 | theorem | y > 0 | PARAMETERS ONLY | `w_nuB_root` | |
| 32 | Law.ynu_deriv_gt_one | DRV1/Law.lean:283 | theorem | y > 0 | PARAMETERS ONLY | `w_ynu_deriv_gt_one` | |
| 33 | Law.ynu_hasDeriv | DRV1/Law.lean:270 | theorem | y > 0 | PARAMETERS ONLY | `w_ynu_hasDeriv` | |
| 34 | Newton.approx_identity | DRV1/Newton.lean:465 | theorem | psi continuous, compact support | WITNESSED | `w_approx_identity` (bump; limit 4 pi) | |
| 35 | Newton.harmonic_decay_zero | DRV1/Newton.lean:207 | theorem | h C^2, lap3 h = 0, h -> 0 at infinity | WITNESSED | `w_harmonic_decay_zero` (h = 0) | the class is {0} BY DESIGN: its conclusion is h = 0 (Liouville / maximum principle); the zero witness is the statement's own element, said so |
| 36 | Newton.ibp_kEps | DRV1/Newton.lean:427 | theorem | eps > 0; psi C^2, compact support | WITNESSED | `w_ibp_kEps` (bump, eps = 1) | |
| 37 | Newton.kernel_lap_identity | DRV1/Newton.lean:610 | theorem | psi C^2, compact support | WITNESSED | `w_kernel_lap_identity` (bump; value -4 pi) | |
| 38 | Newton.kernel_locInt | DRV1/Newton.lean:53 | theorem | none | NO HYPOTHESES | `w_kernel_locInt` | |
| 39 | Newton.lap_convK | DRV1/Newton.lean:562 | theorem | rho C^2, compact support; x | WITNESSED | `w_lap_convK` (bump, x = 0) | |
| 40 | Newton.lap_kEps | DRV1/Newton.lean:258 | theorem | eps > 0; x in R^3 | PARAMETERS ONLY | `w_lap_kEps` (eps = 1, x = 0) | |
| 41 | Newton.mass_source | DRV1/Newton.lean:339 | theorem | none | NO HYPOTHESES | `w_mass_source` | |
| 42 | Newton.newtonPot_contDiff | DRV1/Newton.lean:64 | theorem | rho compact support, C^2 | WITNESSED | `w_newtonPot_contDiff` (bump) | |
| 43 | Newton.newtonPot_decay | DRV1/Newton.lean:648 | theorem | rho continuous, compact support | WITNESSED | `w_newtonPot_decay` (bump) | |
| 44 | Newton.newton_poisson | DRV1/Newton.lean:631 | theorem | rho C^2, compact support | WITNESSED | `w_newton_poisson`, `w_newton_poisson_nontrivial` (lap3 u (0) = 4 pi) | |
| 45 | Newton.phantomV_bound | DRV1/Newton.lean:749 | theorem | a0 > 0; g in R^3 | PARAMETERS ONLY | `w_phantomV_bound` (g = ax 0) | |
| 46 | Newton.phantomV_continuous | DRV1/Newton.lean:763 | theorem | a0 > 0 | PARAMETERS ONLY | `w_phantomV_continuous` | |
| 47 | Newton.phantomV_far | DRV1/Newton.lean:786 | theorem | a0, r > 0; norm g <= C/r^2 | PARAMETERS ONLY | `w_phantomV_far` (g = ax 0, C = r = 1) | non-zero g |
| 48 | Newton.poisson_unique_decaying | DRV1/Newton.lean:717 | theorem | rho C^2, compact support; u C^2, lap3 u = 4 pi G rho, u -> 0 | WITNESSED | `w_poisson_unique_decaying` (rho = bump, u = newtonPot 1 bump) | u is not zero (`w_newton_poisson_nontrivial`) |
| 49 | Newton.remove_reg | DRV1/Newton.lean:515 | theorem | phi continuous, compact support | WITNESSED | `w_remove_reg` (bump) | |
| 50 | Scale.Z_bounds | DRV1/Scale.lean:92 | theorem | none | NO HYPOTHESES | `w_Z_bounds` | |
| 51 | Scale.Zfoot_eq | DRV1/Scale.lean:85 | theorem | none | NO HYPOTHESES | `w_Zfoot_eq` | |
| 52 | Scale.a0_alt_footing | DRV1/Scale.lean:110 | theorem | kappa = 1/2; G, H > 0 | PARAMETERS ONLY | `w_a0_alt_footing` | |
| 53 | Scale.a0_alt_general | DRV1/Scale.lean:101 | theorem | G, H > 0 | PARAMETERS ONLY | `w_a0_alt_general` | |
| 54 | Scale.a0_canonical_footing | DRV1/Scale.lean:115 | theorem | kappa = 1/2; G, H > 0; Omega_L >= 0 | PARAMETERS ONLY | `w_a0_canonical_footing` (Omega_L = 7/10) | |
| 55 | Scale.a0_canonical_general | DRV1/Scale.lean:123 | theorem | Omega_L >= 0 | PARAMETERS ONLY | `w_a0_canonical_general` | |
| 56 | Scale.a0_const | DRV1/Scale.lean:163 | theorem | rho_L : R -> R with derivative 0 at every t | WITNESSED | `w_a0_const` (rho_L = 7) | class = constant functions BY DESIGN (`zero_deriv_class_is_constants`); a non-zero constant is the statement's own element, said so |
| 57 | Scale.a0_lambda_form | DRV1/Scale.lean:139 | theorem | kappa = 1/2; c, G > 0; Lambda >= 0 | PARAMETERS ONLY | `w_a0_lambda_form` | |
| 58 | Scale.btfr | DRV1/Scale.lean:28 | theorem | G, M, a0 > 0 | PARAMETERS ONLY | `w_btfr` | |
| 59 | Scale.btfr_tied | DRV1/Scale.lean:59 | theorem | G, M, kappa, c, rho > 0 | PARAMETERS ONLY | `w_btfr_tied` | |
| 60 | Scale.dim_unique | DRV1/Scale.lean:68 | theorem | alpha, beta, gamma in Q (no proposition) | NO HYPOTHESES | `w_dim_unique` (the left side met at (1, 1/2, 1/2)) | |
| 61 | Scale.footing_ratio | DRV1/Scale.lean:130 | theorem | kappa, c, G, H > 0; Omega_L >= 0 | PARAMETERS ONLY | `w_footing_ratio` | |
| 62 | Scale.kappa_of_a0 | DRV1/Scale.lean:149 | theorem | c, G, rho > 0 | PARAMETERS ONLY | `w_kappa_of_a0` | |
| 63 | Scale.rho_const_of_bianchi | DRV1/Scale.lean:158 | theorem | rho_L with derivative 0 at every t | WITNESSED | `w_rho_const_of_bianchi` (rho_L = 7) | as row 56: constants by design |
| 64 | StaticSphere.EL | DRV1/Spine.lean:107 | structure field (Prop-valued: P-EL) of `StaticSphere` | - | not a theorem | `w_StaticSphere_EL` (sphere1.EL); also `StaticSphere.pointMass` | modelled with rho != 0; spine says ELV1 now derives it (`ELV1.D3.spherical_consistency`), not checked here |
| 65 | StaticSphere.deep | DRV1/Spine.lean:139 | theorem | S : StaticSphere; G, a0, r > 0 | WITNESSED | `w_StaticSphere_deep` (sphere1) | |
| 66 | StaticSphere.law | DRV1/Spine.lean:126 | theorem | S; G, a0 > 0 | WITNESSED | `w_StaticSphere_law` (sphere1) | |
| 67 | StaticSphere.law_rule4 | DRV1/Spine.lean:130 | theorem | S; a0 > 0 | WITNESSED | `w_StaticSphere_law_rule4` (sphere1) | |
| 68 | StaticSphere.lensing | DRV1/Spine.lean:154 | theorem | S; G, a0, r > 0; dPhi = g(r) | WITNESSED | `w_StaticSphere_lensing` (sphere1) | |
| 69 | StaticSphere.newton_limit | DRV1/Spine.lean:134 | theorem | S; G, a0, r > 0 | WITNESSED | `w_StaticSphere_newton_limit` (sphere1) | |
| 70 | StaticSphere.phantom | DRV1/Spine.lean:144 | theorem | S; G, a0, r > 0 | WITNESSED | `w_StaticSphere_phantom` (sphere1) | |
| 71 | StaticSphere.pointMass | DRV1/Spine.lean:159 | def (a StaticSphere) | G, a0, m > 0 | PARAMETERS ONLY | `pm1`, `w_pointMass` (G = a0 = m = 1) | rho = 0 by design (point mass) |
| 72 | StaticSphere.x | SPINE.md line 82 (notation) | not a declaration (notation, as row 13) | - | not a theorem | - | extraction artefact |

## Counts (72 names)

- NO HYPOTHESES: 8
- PARAMETERS ONLY: 32 (31 theorems and the def `StaticSphere.pointMass`)
- WITNESSED: 28 (of these, 3 hold only the zero or constant element BY DESIGN, their conclusion: `harmonic_decay_zero`,
  `rho_const_of_bianchi`, `a0_const`)
- DEGENERATE: 0
- EMPTY: 0
- CONDITIONAL ON AN OPEN ITEM: 0
- NOT DECIDED: 0
- not a theorem: 4 (`FormB.Lstar` and `StaticSphere.EL`, structure fields, both modelled; `FormB.x` and
  `StaticSphere.x`, the spine's notation line, not declarations)
- ROW TEXT TO CHECK: 0

## SC2: Prop-valued structures and `def … : Prop` used as hypotheses

None in part A1. The structures taken as hypotheses, `DRV1.FormB` and `DRV1.StaticSphere G a0`, live in `Type` (they
carry data) with Prop-valued fields; models: `FormB.consistent` (record) and `P0` (here); `StaticSphere.pointMass`
(record, rho = 0) and `sphere1` (here, rho(r) = r). The other hypotheses are Mathlib predicates (`ContDiff ℝ 2`,
`HasCompactSupport`, `Continuous`, `HasDerivAt`, `Tendsto`); none asks the top of the smoothness scale.

## SC3: points restricted to a record-defined set

None. Points are restricted only by `0 < r`, `r ≠ 0`, `0 < eps` (sets of Mathlib/ℝ, non-empty, met at 1), the filter
`𝓝[>] 0` (non-trivial), and the footing enumeration `Footing` (both constructors used in `w_FormB_btfr_limit`).

## SC1 / SC4 (within part A1 only)

No `ContDiff ℝ ⊤` or `ω` in the hypotheses of these 72 names (Newton asks order 2). No contradictory pair found after
unfolding one level (the only "f = 0" style class is `harmonic_decay_zero`'s, which is the theorem's conclusion).

## Twin

`twins/NVA1_A1_T.lean`: the Newton witness `bump` replaced by the zero function. It still meets C^2 and compact support,
but `bump_zero : bump 0 = 1` fails: exit 1, one error, `NVA1_A1_T.lean:25:34: error: unsolved goals ⊢ False`.

## Files read (sha256 of the working-tree copy; the lead compares with origin)

- DRV1/Law.lean 47977d20e4017c54ee973a579a926a5d9b9cb10fd6e59973bf851ec7e463688f
- DRV1/Field.lean 0e6e909e273e7ee0b645e412c6f6e20b17b521b5c2bde2322d8e974af2fd9634
- DRV1/Scale.lean 1f6cc1f7eb05532f35628db0a3ec03ab1cdb579e42f656d378af0ab70f805ca5
- DRV1/Newton.lean 1adaf7934d4faae540e66374c104691467f8fb3e45fb44fbf7719061f0625b89
- DRV1/Spine.lean ba25f74e66ef36c72d0fc77d2ad2bb3dd4dcb69c0745ad42a4c1bc511209ad98
- DRV1/Cosmo.lean, DRV1/Phantom.lean, DRV1/Lensing.lean: grep only (helper names), sha256 709da829..., e5aa7b53...,
  fb61507e...
- closure_2026_12_10/DRV1_derivation_spine/SPINE.md (rows S1, S2b, S9, S10c-disc, S17, G10, line 82)
- Mathlib `Analysis/Calculus/BumpFunction/Basic.lean`, `InnerProduct.lean` (lemma names only)

Git was not run by this part (rule of the part); the comparison with origin is left to the lead. The session's start
snapshot lists none of these DRV1 files as modified.
