# PNF1 part SPN1, second pass: hypotheses of the FAITHFUL entries

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Second, independent reader. Scope: the 69 entries the first pass (`PNF1_SPN1.md`, this folder) graded FAITHFUL.
Question per entry: does the note state every proposition-valued hypothesis of the Lean declarations it rests on, and
does it claim no stronger conclusion? The first pass's "Lean statement in brief" column was not used; every
declaration below was opened in source.

## Input

- Note: `closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/SPN1_spine_note_2026.tex` with `SPN1_facts_macros.tex`
  (macros expanded by hand where a sentence carries one).
- Spine rows at the note's pin: `git show 5c381e3395:closure_2026_12_10/DRV1_derivation_spine/SPINE.md`.
- Lean: `fable_independent_2026/lean_2026/{DRV1,ELV1,ELV2,PNX1}`. `git diff --stat 5c381e3395 HEAD` over these four
  folders lists 22 new files and no modified file, so every cited file is read in the working tree. File:line below is
  relative to `fable_independent_2026/lean_2026/`.

Hypothesis classes (criteria step 2): (a) stated in the sentence or its paragraph; (b) stated elsewhere in the note
(line given); (c) NOT stated and MATERIAL; (d) not stated, immaterial.

## Table

| # | line | Lean declarations opened (file:line) | hypotheses / conclusion vs note | verdict | gap |
|---|---|---|---|---|---|
| 1 | 11 | spine as a whole | title qualifies itself | KEEP FAITHFUL | - |
| 2 | 20-21 | sources of the four folders (no `axiom` code line, grep) | no physics axiom: true | KEEP FAITHFUL | - |
| 4 | 23-25 | ELV1/Radial.lean:204 `law_of_stationary`, :217 `staticSphereOfStationary`; DRV1/Field.lean:73 `spherical_law` | phi C^2 on (0, inf) (d); phi' > 0 at every r > 0 (d: with g_N > 0 a stationary point has no other sign); g_N > 0 at every r > 0, i.e. M(r) > 0 (d); g_N = G M/r^2, M' = 4 pi r^2 rho (d, Newton); regularity r^2(mu g - g_N) -> 0 at 0+ (d, a boundary condition: no extra central source); the radial functional is defined, not reduced from 3-D (first pass notes it; the 3-D link is at the equation) | KEEP FAITHFUL | - |
| 5 | 25-26 | ELV1/Domain3.lean:268 `formB_stationaryU_iff`, :288 `formB_weakU_iff`; ELV1/Nulls3.lean:122 `Jv_contDiff` | U open and bounded (a); phi C^2 on all of space (b, line 153, 177-178); rho continuous on closure U (b, 178); variations C^1 compactly supported in U (d) | KEEP FAITHFUL | - |
| 6 | 26 | ELV2/Unique.lean:265 `formB_weak_unique`, :276 `formB_strong_unique` | phi1, phi2 C^1 on all of space (b, 191 "solutions below C^1"); strong form also asks C^1 fluxes (d for C^2 potentials); Dirichlet test class (a) | KEEP FAITHFUL | - |
| 7 | 26 | DRV1/Newton.lean:631 `newton_poisson`, :717 `poisson_unique_decaying`, :64, :648 | rho C^2 with compact support (b, 198); uniqueness among C^2 decaying solutions (b, 198-200) | KEEP FAITHFUL | - |
| 14 | 54-55 | DRV1/Law.lean:42 `F` (definition) | named as postulate P1 (a) | KEEP FAITHFUL | - |
| 16 | 64-65 | DRV1/Field.lean:26, :37 `gauss_form`, :73 `spherical_law`; Law.lean:148, :167 | as entry 4; P-EL is a hypothesis here, supplied by ELV1 (a, "from the field equation") | KEEP FAITHFUL | - |
| 17 | 65-67 | Law.lean:175, :184, :222; Scale.lean:28 `btfr`; Spine.lean:83 `btfr_limit` | y > 0 (d); BTFR for a point mass M > 0 (d: the far-field limit of any bounded mass) | KEEP FAITHFUL | - |
| 18 | 71 | Scale.lean:68 `dim_unique` | rational exponents of a monomial; dimension equations typed in. "exponents of the tie" presupposes the monomial form (d) | KEEP FAITHFUL | the monomial form as a postulate is entry 15's gap (first pass), not a new one |
| 19 | 71-72 | Scale.lean:110 `a0_alt_footing`, :92 `Z_bounds` | kappa = 1/2 (a); G, H > 0 (d) | KEEP FAITHFUL | - |
| 20 | 73 | Scale.lean:130 `footing_ratio` | kappa, c, G, H > 0, Omega_L >= 0 (a/d) | KEEP FAITHFUL | - |
| 23 | 74 | Phantom.lean:98 `phantom_density_nonneg`, :55 `phantom_density`; Spine.lean:144 | spherical (a); rho >= 0 (a); the formula is the density where M(r) > 0 (d) | KEEP FAITHFUL | - |
| 24 | 76-78 | POSTULATES count; ELV1 FRW/Bianchi | count sentence; it inherits the all-time restriction of the Bianchi route (first pass entries 45, 77), no new gap | KEEP FAITHFUL | - |
| 25 | 83-84 | all PROVED rows | every PROVED word has a Lean theorem; sympy parts said at 213-219, 309-310 | KEEP FAITHFUL | - |
| 26 | 84-85 | Law.lean:42 `F`; Perturb.lean:33 `csClock := 0`; Hierarchy.lean:22 `vClock := 0`; Spine.lean structures | "the postulates are fields of explicit structures or hypotheses": the cold component's sound speed and velocity parameter enter as DEFINITIONS fixed at 0, not as fields or hypotheses (c); the static Lagrangian is a definition (P1, stated at 55, so d) | RE-GRADE STRONGER IN PROSE (L-M) | physics premises also enter as definitions; the S13d reduction (entry 59) is true because of them |
| 27 | 85-86 | Spine.lean:93 `consistent`, :159 `pointMass`, :235 `exists_bg` | each structure inhabited: literally true. That `Background` has no member with matter and rho_L >= 0 is the gap of first-pass entries 56, 58, not a stronger claim here | KEEP FAITHFUL | - |
| 28 | 86-88 | `*_axioms.out` | counts not re-run | KEEP FAITHFUL | - |
| 29 | 88 | grep over the four folders | 0 code-line hits for sorry, native_decide, axiom | KEEP FAITHFUL | - |
| 31 | 114 | as 27 | as 27 | KEEP FAITHFUL | - |
| 32 | 115 | Law.lean:72 `flux_from_F` | G, a0 > 0, g > 0 (d) | KEEP FAITHFUL | - |
| 33 | 116 | ELV1 radial (Radial.lean:145) and D3 (Domain3.lean:268, :288; Nulls3.lean:203) | PARTIAL; residual at 153-154 names C^2 on all space, bounded U, existence | KEEP FAITHFUL | - |
| 34 | 117 | Field.lean:26, :37 | P-EL, Newton, M', regularity (d, as 4) | KEEP FAITHFUL | - |
| 35 | 118 | Law.lean:50, :67 | x > 0 (d) | KEEP FAITHFUL | - |
| 36 | 119 | Law.lean:102, :127, :148, :167; Field.lean:73; Spine.lean:126; Radial.lean:204 | as 4, 16 | KEEP FAITHFUL | - |
| 37 | 120 | Law.lean:175, :184, :192, :201; Spine.lean:134 | a0, g_N > 0 (d) | KEEP FAITHFUL | - |
| 38 | 121 | Law.lean:213, :222, :236 | y > 0 (d) | KEEP FAITHFUL | - |
| 39 | 122 | Scale.lean:28, :59; Spine.lean:83 | point mass (d, as 17); rho > 0 on the tie (d) | KEEP FAITHFUL | - |
| 40 | 123 | Scale.lean:68 | as 18 | KEEP FAITHFUL | - |
| 41 | 124 | Scale.lean:101, :110, Zfoot_eq, :92; Spine.lean `a0_alt_value` | kappa = 1/2 (b, 71) | KEEP FAITHFUL | - |
| 42 | 125 | Scale.lean:115, :123, :130; Spine.lean `a0_canonical_value`, `footings_ratio` | Omega_L >= 0 (d) | KEEP FAITHFUL | - |
| 43 | 126 | Scale.lean:139 `a0_lambda_form` | kappa = 1/2, Lambda >= 0, rho_L = Lambda c^2/(8 pi G) (d) | KEEP FAITHFUL | - |
| 46 | 129 | Phantom.lean:29, :32 | y > 0, M >= 0 (d) | KEEP FAITHFUL | - |
| 47 | 130 | Phantom.lean:55; Spine.lean:144 | M' = 4 pi r^2 rho, M(r) > 0, r > 0 (d) | KEEP FAITHFUL | - |
| 48 | 131 | Phantom.lean:98; Law.lean `ynu_deriv_gt_one` | as 23 | KEEP FAITHFUL | - |
| 49 | 132 | Disc.lean:40 `slab_exact`, :49 `cylinder_exact`, :77, :85 `phantom_negative_iff`, :100 `qumond_projection`; ELV2; Newton; Split; Solve2; Assemble | slab/cylinder start from the one-dimensional curl-free relation (g' = (nu g_N)', with g(0) = g_N(0) = 0) (d for this row, which does not say AQUAL; see 94); the sign condition is the vacuum one (rho = 0 hard-coded) and takes nu' < 0 as a hypothesis (d: the negative-phantom regions are in vacuum); projection: Helmholtz split is a hypothesis (b, 239-241); PARTIAL residual at 155-161 | KEEP FAITHFUL | minor: "in vacuum" could be added to the row |
| 50 | 133 | Lensing.lean:21, :24, :28; Spine.lean:154 | Phi = Psi (a, "under no slip"); light bends by grad(Phi + Psi) is a literature premise (d) | KEEP FAITHFUL | - |
| 51 | 134 | Lensing.lean:34, :40, :43 | linear order for the cancellation (d: Phi, Psi are weak-field potentials); Omega != 0 (d) | KEEP FAITHFUL | - |
| 52 | 135 | Solar.lean:20 | a0, g_N > 0 (d) | KEEP FAITHFUL | - |
| 54 | 137 | Solar.lean:40 `alpha1_clock`, :45 `alpha2_clock`, :55, :69 `cT_clock`; PNX1/Extract.lean:69 `khronon_alpha2_eq_closed`, :76, :83, :88 `derived_zero_at_c14_zero` | `alpha1_clock` asks K_B != 0; `alpha2_clock` and `khronon_alpha2_eq_closed` ask c2 != 0 and c14 != 2. Action (A) has c1 = c2 = c3 = 0 (213), so these reductions hold for the khronon off the action, not at it. At the action the only Lean line is `derived_zero_at_c14_zero`, which evaluates a formula derived for c2 != 0 at any c2, c2 = 0 included (Lean's x/0 = 0; the numerator is 0 there). c_T: `cT_clock` is 1/(1 - (K_B - K_B)) = 1 on the literature formula (b, 289-290). The note says the FJ forms are 0/0 at the action and the zeros are sympy's (b, 213-228) | UNSURE | the row's bare "alpha1, alpha2, c_T PROVED" can be read as Lean values at the action; the hypotheses K_B != 0, c2 != 0 exclude the action, but section 5 says in prose that the formulas fail there. A reader of the whole note is told; a reader of the table row is not |
| 55 | 138 | PPN.lean:31 `static_linear`, :71 `beta_one`; PNDerive.lean:251 `beta_from_action`; PNX1/Extract.lean:29 | alpha_c != 2 (d; action has alpha_c = 0); gamma = 1 enters beta_from_action as input from the linear step (d); variation is sympy (b, 162-165) | KEEP FAITHFUL | - |
| 59 | 142 | Perturb.lean:33 `csClock`, :36 `cdm_reduction`, :42 `pressure_bound`; Hierarchy.lean:22 `vClock`, :36 `cold_moments_frozen`, :52 `cold_reduction` | the reduction is evaluated at w = 0 and eps = 0 (arguments set by hand), c_s^2 = `csClock` and v = `vClock`, both DEFINED as 0; `pressure_bound` takes 0 <= c_s^2 <= 1e-9 as a hypothesis. That the cold component has w = 0, no sound speed and no velocity dispersion is the content of "reduce to the cold-dust equations"; Lean assumes it (c). Residual at 166-167 names numerics, the equations' literature form and the fitted share, not this | RE-GRADE STRONGER IN PROSE (M) | the cold component's w, c_s^2 and velocity parameter are set to 0 by definition, not derived from the clock action |
| 61 | 144 | Health.lean:23, :28, :32, :47, :75, :82, :101, :106, :112; Scalar.lean:82 `reduced_scalar`, :90 `scalar_healthy`, :113; G8bChain | A1 items are algebra on action (A)'s K(Q) and FRW entries with a, K, N > 0, H != 0 (d). A2's scalar health is KM1's khronometric family on 0 < eps, 0 < alpha < 2 (Scalar.lean:90); the note states neither the range nor whether action (A) (no alpha_c term) lies in it; residual (168-170) says the quadratic action's derivation is computer algebra | UNSURE | whether "clock health" overstates depends on whether action (A) maps into KM1's range 0 < alpha < 2, which the Lean does not say and I could not settle from the note |
| 65 | 153-154 | as 5, 33 | spherical part also asks phi' > 0 (d, as 4) | KEEP FAITHFUL | - |
| 66 | 155-161 | entries 82-88 | residual list matches the spine | KEEP FAITHFUL | - |
| 67 | 162-165 | as 55 | - | KEEP FAITHFUL | - |
| 68 | 166-167 | as 59 | the residual list matches the spine's; its omission is entry 59's gap | KEEP FAITHFUL | - |
| 69 | 168-170 | as 61 | - | KEEP FAITHFUL | - |
| 70 | 174-175 | ELV1/Radial.lean:145 `radial_stationary_iff`; Variation.lean:241 | a < b; phi C^2 on [a, b]; phi' > 0 on [a, b] (not stated); rho continuous. With the next sentences stressing that nulls are included in 3-D, a reader may assume the spherical iff covers g = 0 too. In spherical symmetry with M(r) > 0 a solution has g > 0, and the 3-D theorem (entry 72) covers a spherically symmetric C^2 phi with nulls | KEEP FAITHFUL | minor: "for an inward field (g > 0)" could be added |
| 71 | 175-177 | Variation.lean:61, :124, :217, :241 | method description; variations C^1 vanishing at both ends (d) | KEEP FAITHFUL | - |
| 72 | 177-179 | Domain3.lean:268 | all hypotheses stated in the sentence (a); "phi C^2" is on all of space (b, 153) | KEEP FAITHFUL | - |
| 73 | 179-181 | Nulls3.lean:122 `Jv_contDiff`; Domain3.lean:268 | a0 > 0 (d) | KEEP FAITHFUL | - |
| 74 | 181 | Domain3.lean:311 `null_forces_vacuumU` | C^2 (a), stationary on bounded open U, rho continuous on closure (b); conclusion rho(x) = 0 at a null = "no null inside matter" | KEEP FAITHFUL | - |
| 76 | 183 | Domain3.lean:288 | phi C^1 (a: "only once differentiable") | KEEP FAITHFUL | - |
| 78 | 187-188 | ELV2/Monotone.lean:84 `JB_strictMono` | a0 > 0 (d) | KEEP FAITHFUL | - |
| 79 | 188-190 | ELV2/Unique.lean:91 `weak_unique`, :265, :276, :288 `poisson_unique`; ELV2/Wire.lean:38 `stationary_is_weak`, :61 `stationary_unique` | box uniqueness: C^1 potentials (b, 191). Last clause: `stationary_unique` asks both fields C^2 AND grad phi != 0 at every point of the closed box (hnz1, hnz2), because `stationary_is_weak` goes through the null-free `formB_stationary3_iff`; not stated (c). A box around a galaxy centre or a saddle between two masses contains a null, so the declared theorem excludes the generic 3-D case. The null-inclusive statement would follow from `formB_stationaryU_iff` plus `formB_strong_unique` with `Jv_contDiff`, but it is not a declaration on the spine | RE-GRADE STRONGER IN PROSE (H) | "two stationary points coincide" is proved only for C^2 fields with no field null anywhere on the closed box |
| 80 | 190-191 | ELV2 RESULT | word and residuals quoted | KEEP FAITHFUL | - |
| 82 | 197-200 | Newton.lean:64, :631, :648, :717 | rho C^2, compact support (a); uniqueness among C^2 decaying (a, context) | KEEP FAITHFUL | - |
| 83 | 200-201 | Newton.lean | count not recounted | KEEP FAITHFUL | - |
| 84 | 201-202 | Newton.lean:763 `phantomV_continuous`, :749, :786 | a0 > 0 (d); continuity of V as a map of g (a) | KEEP FAITHFUL | - |
| 85 | 203 | Split.lean:146 `monopole_gradient`, :352 `gN_multipole`, :411 `phantom_remainder_decay` | rho continuous, support in a ball, centre of mass at 0, G M > 0, |x| >= 2R (d: origin choice, positive mass, far zone) | KEEP FAITHFUL | - |
| 87 | 205-206 | Solve2.lean:293, :471 `phiW_weak` | W continuous with abs W <= C/(1 + abs y)^3 (a); tests C^3 compactly supported (d) | KEEP FAITHFUL | - |
| 88 | 206-208 | Assemble.lean:302 `qumond_weak_solve` | rho continuous, support in a closed ball, centre of mass 0, G int rho > 0 (b: compact support at 208; rest d); tests C^3 (d) | KEEP FAITHFUL | - |
| 91 | 218-219 | PNX1/Extract.lean:29, :53, :64, :88 | equations typed from sympy (a) | KEEP FAITHFUL | - |
| 92 | 222-228 | PNX1/Extract.lean:76 `khronon_vs_km3`, :83 `fj_undefined_at_action` | c2 != 0, c14 != 2 (d: the difference has c2 (2 - c14) in its denominator); `fj_undefined_at_action` checks only that the denominators vanish (numeral identities); the sentence's "0/0" is prose, not claimed as Lean | KEEP FAITHFUL | - |
| 94 | 238-241 | Field.lean:73 `spherical_law`; Disc.lean:40 `slab_exact`, :49 `cylinder_exact` | "The action gives the AQUAL equation, and the two agree exactly in spherical, slab and cylinder symmetry", set against "stays NOT FORMALIZED in Lean" for the general case. Spherical: AQUAL to law, proved. Slab and cylinder: the Lean starts from g' = (nu g_N)' (resp. (R g)' = (R nu g_N)'), the curl-free (QUMOND) one-dimensional form (Disc.lean:7 docstring: "QUMOND's equations reduce to"), with g(0) = g_N(0) = 0 for the slab; AQUAL's one-dimensional reduction and the inversion of mu(abs g/a0) g = g_N for a signed g (law_iff_nu needs g, g_N > 0) are not in Lean (c) | RE-GRADE STRONGER IN PROSE (L-M) | Lean proves QUMOND = rule in slab and cylinder, and AQUAL = rule only in spherical symmetry |
| 96 | 262-264 | Law, Phantom, Lensing, Solar, Cosmo take a0 or nothing as a parameter; Scale.lean:59 any kappa > 0 | - | KEEP FAITHFUL | - |
| 97 | 286-288 | Rules.lean:24 `P14Screen`, :58 `P16Joint` | P14 is stated in radius form (r < L*), which the sentence's "covariant key is not defined" already concedes (a) | KEEP FAITHFUL | - |
| 98 | 303-304 | all | - | KEEP FAITHFUL | - |

## Counts

| verdict | entries |
|---|---|
| KEEP FAITHFUL | 63 |
| RE-GRADE STRONGER IN PROSE | 4 (26, 59, 79, 94) |
| UNSURE | 2 (54, 61) |
| total read | 69 |

Minor notes, kept FAITHFUL: 49 (sign condition is the vacuum one), 70 (spherical iff assumes g > 0).

## Re-graded entries with corrected sentences

| # | line | gap (Lean file:line) | corrected sentence (one line) | confidence |
|---|---|---|---|---|
| 26 | 84-85 | premises entered as definitions: `csClock := 0` (DRV1/Perturb.lean:33), `vClock := 0` (DRV1/Hierarchy.lean:22), besides `F` (DRV1/Law.lean:42) | "No physics premise is a Lean axiom: the postulates are fields of explicit structures, hypotheses of the theorems, or definitions (the static Lagrangian F, and the cold component's sound speed and velocity parameter, set to zero)." | L-M |
| 59 | 142 | w = 0 and eps = 0 set by hand; c_s^2 and v defined as 0 (DRV1/Perturb.lean:33-39, DRV1/Hierarchy.lean:22, :36) | S13d: "early-universe perturbations reduce to the cold-dust equations when the cold component's w, sound speed and velocity parameter are zero (taken as input, not derived from the clock action)" | M |
| 79 | 188-190 | `ELV2.stationary_unique` asks C^2 and grad phi != 0 on the whole closed box for both fields (ELV2/Wire.lean:61-64) | "... so do the two linear Poisson steps of QUMOND, and two twice-differentiable stationary points with no field null on the closed box and equal boundary values coincide." | H |
| 94 | 238-241 | slab and cylinder theorems start from the curl-free one-dimensional relation (DRV1/Disc.lean:40-41, :49-50); AQUAL's slab and cylinder reductions are not in Lean | "The action gives the AQUAL equation; AQUAL and the algebraic rule agree exactly in spherical symmetry, and QUMOND and the rule agree exactly in slab and cylinder symmetry (proved from the one-dimensional curl-free equations)." | L-M |

## UNSURE entries

- 54 (S12c, line 137): the Lean reductions of alpha1, alpha2 ask K_B != 0 and c2 != 0, i.e. hold off action (A); at the
  action the Lean evaluates a c2 != 0 formula through Lean's division convention. Section 5 says in prose that the
  literature forms are 0/0 at the action and that the zeros are computer algebra, so the restriction is stated
  elsewhere, but not near the row. A lead decision: if the row is read with section 5, KEEP; if alone, a corrected
  row would read "aether parameters alpha1, alpha2 (khronon algebra off the action; zeros at the action by computer
  algebra), c_T (literature formula)".
- 61 (S14b, line 144): `Scalar.scalar_healthy` holds for KM1's family on 0 < eps, 0 < alpha < 2. The note does not
  state the range, and the Lean does not say whether action (A), which has no alpha_c term, lies in it. Settling
  this needs the record's map from action (A) to KM1's (eps, alpha), which I did not find in the note.

## Limits

- Compares sentences with Lean statements; proves nothing; numbers, data and gate words are outside.
- The materiality calls (c versus d) are judgement; the reason is given per entry.
- Counts (entries 28, 83) were not re-run. No note, kit, Lean or other file was edited.
