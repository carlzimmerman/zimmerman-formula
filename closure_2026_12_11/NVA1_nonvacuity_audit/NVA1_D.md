# NVA1 part D — black-hole and held-clock names, the controls, the masters, scans SC1 and SC4

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `FROZEN_CRITERIA.md` (verdict words used exactly). Input: the `## part D` block of `NVA1_INPUT_LIST.txt`
(11 names), the controls and masters named in the criteria, and the SC1 / SC4 scans over the whole Lean record.

## Lean files (namespace `NVA1.D`)

| file | content | theorems |
|---|---|---|
| `NVA1_D.lean` | Job 1 witnesses; SC4 instances outside the black-hole lanes | 25 |
| `NVA1_D_Ctrl.lean` | the chart point `x0`, one witness per `BHS1/Stationary.lean` theorem, `VarOK` degenerate, the copy `BHS1H.A7.VarOK` degenerate | 93 |
| `NVA1_D_HIL.lean` | explicit `VarOKs` bump variation, HIL1 controls, masters with the law on | 17 |
| `NVA1_D_SC4.lean` | SC4 instance for `H047` (intermediate value theorem) | 5 |
| `NVA1_D_SC4BH.lean` | SC4 instances for the black-hole / held-clock lanes; `BHS1H.A9.stationary_on_wide_domain` degenerate | 22 |
| `twins/NVA1_D_T.lean` | twin of `bumpVar_ok` + `bumpVar_ne` with the bump replaced by the zero variation | must fail |

Build (scratch, outside the repository): each file compiled with the record's compiled modules on the path; record
modules without a compiled file were compiled from source into the scratch folder (`HCK1`, `HCK1_A1`, `HCK1_A3`,
`HCK1_A4`, `BHS1.Stiff`, `BHS1.Motion`, `BHS1.H.Bifurcation`, `BHS1.H.Covariant`, `BHS1.H.Variations`,
`BHS1.H.Stationary`, `BHS1.H.Interior`, `KOIDE_GAP`, `FP_dark_sector_kick_splitting`, `H047_noether_charge_clustering`),
all exit 0. Lane files: all five exit 0, 0 errors, no `sorry` line. `check_D.lean`: `#print axioms` on all 162 lane
theorems, 162 on `[propext, Classical.choice, Quot.sound]`. Twin: exit 1, one error,
`twins/NVA1_D_T.lean:13:107: error: unsolved goals ⊢ False` (the admissibility part elaborates; the non-triviality
clause `zeroVar.G 0 0 x0 ≠ 0` fails). No `sorry`, `admit`, `axiom`, `native_decide`, no `maxHeartbeats` option.

Explicit objects used throughout: chart point `x0 = (t, r, theta, phi) = (0, 4, 1, 0)` with M = 1, Lambda = 0
(`x0_mem : x0 ∈ D6 (US 1 0)`, `D6_US_nonempty`; `x0_mem_Uall`, `D6_Uall_nonempty` for GRAVCERT's `D6 Uall`); jet
direction `k1` (every slot 1); variation `δ1` (every field 1); `W(x) = x^2`, `F(x) = x` (`hW2`, `hF1`); the explicit
`HIL1.A7s.VarOKs` variation `bumpVar` (a `ContDiffBump` of radii 1/8, 1/4 about x0 in every inverse-metric slot,
`bumpVar_ok`, `ball_sub : closedBall x0 (1/4) ⊆ D6 (US 1 0)`, `bumpVar_ne : bumpVar.G 0 0 x0 ≠ 0`).

## Job 1: the eleven part-D names

| # | name | declaration (file:line) | kind | hypotheses (short) | verdict | Lean witness / proof | note |
|---|---|---|---|---|---|---|---|
| 1 | `BHR1.TH_at_a0` | `fable_independent_2026/lean_2026/DRV1/BHR1.lean:90` (byte-identical copy `closure_2026_12_10/BHR1_black_hole_relations/BHR1.lean:90`, the one compiled) | theorem | 0 < c, 0 < G, 0 < a0 | PARAMETERS ONLY | `NVA1.D.w_TH_at_a0` (all = 1) | spine C3 PROVED (identity); no condition missing |
| 2 | `BHR1.weight_formB` | `DRV1/BHR1.lean:31` | theorem | 0 < sigma, G, R; 0 ≤ a0 | PARAMETERS ONLY | `w_weight_formB` | spine C2 states its two outside inputs |
| 3 | `BHS1.Stiff` | `fable_independent_2026/lean_2026/BHS1/Stiff.lean` | module | — | (module; its 8 theorems below) | — | recorded as a module |
| 3a | `BHS1.blend_deriv_zero` | `BHS1/Stiff.lean:19` | theorem | none | NO HYPOTHESES | `w_stiff_blend` | |
| 3b | `BHS1.raw_bound` | `BHS1/Stiff.lean:23` | theorem | none | NO HYPOTHESES | `w_stiff_raw_bound` | |
| 3c | `BHS1.raw_deriv_zero` | `BHS1/Stiff.lean:28` | theorem | none | NO HYPOTHESES | `w_stiff_raw_deriv` | |
| 3d | `BHS1.lambda_shift` | `BHS1/Stiff.lean:42` | theorem | K ≠ 0 | PARAMETERS ONLY | `w_stiff_lambda_shift` | |
| 3e | `BHS1.linear_rescale` | `BHS1/Stiff.lean:47` | theorem | none | NO HYPOTHESES | `w_stiff_linear_rescale` | |
| 3f | `BHS1.held_rhs_neg` | `BHS1/Stiff.lean:50` | theorem | Y ≤ 0, abs Y < 1, 0 < gN | PARAMETERS ONLY | `w_stiff_held_rhs_neg` (Y = -1/2, gN = 1) | |
| 3g | `BHS1.interface_step` | `BHS1/Stiff.lean:57` | theorem | continuity, derivative, f' < 0, f R = 0 | WITNESSED | `w_stiff_interface_step` (f x = -x, not constant) | |
| 3h | `BHS1.shell_cost` | `BHS1/Stiff.lean:70` | theorem | c ≠ 0, 0 < M, 0 < eps ≤ c^2/(2M) | PARAMETERS ONLY | `w_stiff_shell_cost` (1, 1, 1/2) | |
| 4 | `BHS1.hamiltonian` | `BHS1/Stealth.lean:35` | theorem | r ≠ 0 | PARAMETERS ONLY | `w_hamiltonian` (M = 1, Lambda = 0, r = 4) | |
| 5 | `BHS1.rM_sq` | `BHS1/FarZone.lean:17` | theorem | 0 < GM, 0 < a0 | PARAMETERS ONLY | `w_rM_sq` | spine C1 PROVED |
| 6 | `BHS1.rM_unit` | `BHS1/FarZone.lean:20` | theorem | 0 < GM, 0 < a0 | PARAMETERS ONLY | `w_rM_unit` | |
| 7 | `BHS1H.A10.no_limit_Tp` | `BHS1/H/Bifurcation.lean:190` | theorem | 0 < M (section hypothesis) | PARAMETERS ONLY | `w_no_limit_Tp` (M = 1) | |
| 8 | `HCK1.held_obstruction` | `closure_2026_12_10/HCK1_held_clock_p18/HCK1.lean:126` | theorem | k ≠ 0, A ≠ 0, 2kmvA = 0 | PARAMETERS ONLY | `w_held_obstruction` (k = A = 1, m = 0, v = 5) | |
| 9 | `HCK1.mars_excludes_constant_branch` | `HCK1.lean:94` | theorem | muFloor ≤ mu, mu rMars ≤ 1/10 | PARAMETERS ONLY | `w_mars_excludes_constant_branch`, `muFloor_window` (mu = muFloor) | window not empty |
| 10 | `HCK1A1.N1_no_go` | `HCK1_A1.lean:90` | theorem | linear map, Z1-Z4, dtau ≠ 0 | WITNESSED | `w_N1_no_go`, `w_N1_no_go_nonzero` (V = R x R, div = first projection, T^m = T^Q = (0, 1) ≠ 0, E = 0, dtau = 1) | conclusion E = 0 is the point of the no-go |
| 11 | `HCK1A3.L2a_law_reader` | `HCK1_A3.lean:28` | theorem | 0 < x, 0 < r | PARAMETERS ONLY | `w_L2a_law_reader` | |

Job 1 counts (10 theorems + 8 theorems of the module): PARAMETERS ONLY 12, WITNESSED 2, NO HYPOTHESES 4, DEGENERATE 0,
EMPTY 0, CONDITIONAL 0, NOT DECIDED 0. ROW TEXT TO CHECK: 0.

## Job 2: the controls

### `BHS1/Stationary.lean` (A7), all 65 theorems and lemmas

`VarOK` (`BHS1/Stationary.lean:384`) asks `ContDiff ℝ ⊤` (the analytic level) of every field together with support in
one compact K ⊆ `D6 (US M Lam)`. `NVA1.D.varOK_degenerate` (= `HIL1.varOK_trivial`, type-checked against
`BHS1.A7.VarOK`) proves every field of every admissible variation is zero; `varOK_zero_mem` shows the zero variation
(K = ∅) is admissible; `varOK_unique` shows any two admissible variations are equal. Each `VarOK` theorem is also
applied at the zero variation (`d_<name>`), its only admissible element. File prefix: `fable_independent_2026/lean_2026/BHS1/Stationary.lean`.

| # | name | line | kind | hypotheses (short) | verdict | Lean witness / proof | note |
|---|---|---|---|---|---|---|---|
| 1 | `cfs` | 26 | lemma | ContinuousAt of 4 functions | WITNESSED | `w_cfs` (f i = id) | |
| 2 | `cont_det` | 38 | lemma | continuity of G along J | WITNESSED | `w_cont_det` (J = jline j00 k1) | j00 = hole jet at x0 |
| 3 | `cont_gl` | 42 | lemma | + det ≠ 0 | WITNESSED | `w_cont_gl` | |
| 4 | `cont_dgl` | 50 | lemma | + dG continuity | WITNESSED | `w_cont_dgl` | |
| 5 | `cont_Gm` | 57 | lemma | as 4 | WITNESSED | `w_cont_Gm` | |
| 6 | `cont_Q` | 63 | lemma | G, T1 continuity | WITNESSED | `w_cont_Q` | |
| 7 | `cont_nl` | 69 | lemma | + Q ≠ 0 | WITNESSED | `w_cont_nl` | |
| 8 | `cont_nu` | 74 | lemma | + Q ≠ 0 | WITNESSED | `w_cont_nu` | |
| 9 | `cont_dQ` | 79 | lemma | G, dG, T1, T2, Q ≠ 0 | WITNESSED | `w_cont_dQ` | |
| 10 | `cont_dnl` | 87 | lemma | as 9 | WITNESSED | `w_cont_dnl` | |
| 11 | `cont_A` | 94 | lemma | as 9 + det ≠ 0 | WITNESSED | `w_cont_A` | |
| 12 | `cont_Ldens` | 101 | lemma | 12 hypotheses incl. det < 0 | WITNESSED | `w_cont_Ldens` (W = x^2, F = x) | |
| 13 | `jline_zero` | 137 | lemma | none | NO HYPOTHESES | `w_jline_zero` | |
| 14 | `hasDerivAt_mul_cont` | 141 | lemma | g continuous at 0 | WITNESSED | `w_hasDerivAt_mul_cont` (g = id) | |
| 15 | `W_line` | 153 | lemma | W'(0) = 0, c continuous | WITNESSED | `w_W_line` (W = x^2, c = id) | |
| 16 | `quad_line` | 174 | lemma | none | NO HYPOTHESES | `w_quad_line` | |
| 17 | `line_cont` | 205 | lemma | none | NO HYPOTHESES | `w_line_cont` | |
| 18 | `first_var_line` | 211 | theorem | W, F derivatives; P = dP = 0; det < 0; q > 0 | WITNESSED | `w_first_var_line` (j00, k1, W = x^2, F = x) | |
| 19 | `pd_mul'` | 280 | lemma | line differentiability | WITNESSED | `w_pd_mul'` (f = g = coordinate) | |
| 20 | `pd_sum'` | 288 | lemma | line differentiability | WITNESSED | `w_pd_sum'` | |
| 21 | `dline` | 293 | lemma | f differentiable | WITNESSED | `w_dline` | |
| 22 | `dline_sgcf` | 300 | lemma | x ∈ D6 (US M Lam) | WITNESSED | `w_dline_sgcf` (x0) | SC3 |
| 23 | `sg_cong` | 334 | lemma | none (conclusion over D6) | NO HYPOTHESES | `w_sg_cong` | D6 non-empty: `D6_US_nonempty` |
| 24 | `chart_identity` | 345 | theorem | W, F derivatives; s^2 = 1; δ.P differentiable; x ∈ D6 | WITNESSED | `w_chart_identity` (δ1 ≠ 0, x0) | |
| 25 | `ev_zero` | 396 | lemma | tsupport f ⊆ K, x ∉ K | WITNESSED | `w_ev_zero` (indicator of the unit ball, ≠ 0) | |
| 26 | `pd_ev_zero` | 399 | lemma | f = 0 near x | WITNESSED | `w_pd_ev_zero` (same f, far point) | |
| 27 | `pd_ev_zero'` | 407 | lemma | as 26 | WITNESSED | `w_pd_ev_zero'` | |
| 28 | `pd_eq_fderiv` | 410 | lemma | differentiable at y | WITNESSED | `w_pd_eq_fderiv` | |
| 29 | `wS_pos` | 419 | lemma | r ∈ US M Lam | PARAMETERS ONLY | `w_wS_pos`, `r4_mem` (r = 4) | |
| 30 | `vS_contDiffAt` | 422 | lemma | r ∈ US M Lam | PARAMETERS ONLY | `w_vS_contDiffAt` | conclusion at every level incl. ω |
| 31 | `Jfl_contDiffOn` | 427 | lemma | δ.P analytic (no support condition) | WITNESSED | `w_Jfl_contDiffOn` (δ1, constant 1) | SC1: not rigid here |
| 32 | `Jfl_supp` | 444 | lemma | K closed, supports in K | WITNESSED | `w_Jfl_supp` (K = univ, δ1) | |
| 33 | `Jfl_ev_zero` | 454 | lemma | VarOK | DEGENERATE | `varOK_degenerate`; `d_Jfl_ev_zero` | |
| 34 | `Jfl_diff` | 458 | lemma | VarOK | DEGENERATE | `varOK_degenerate`; `d_Jfl_diff` | |
| 35 | `pdJ_supp` | 463 | lemma | VarOK | DEGENERATE | `varOK_degenerate`; `d_pdJ_supp` | |
| 36 | `pdJ_cont` | 469 | lemma | VarOK | DEGENERATE | `varOK_degenerate`; `d_pdJ_cont` | |
| 37 | `J_cont` | 477 | lemma | VarOK | DEGENERATE | `varOK_degenerate`; `d_J_cont` | |
| 38 | `J_line` | 481 | lemma | VarOK | DEGENERATE | `varOK_degenerate`; `d_J_line` | |
| 39 | `div_integral_zero` | 495 | theorem | VarOK | DEGENERATE | `varOK_degenerate`; `d_div_integral_zero` | |
| 40 | `Dfv_off` | 514 | lemma | VarOK, x ∉ K | DEGENERATE | `varOK_degenerate`; `d_Dfv_off` | |
| 41 | `matter_first_variation_zero` | 539 | theorem | VarOK + W, F | DEGENERATE | `varOK_degenerate`; `d_matter_first_variation_zero` | |
| 42 | `stealth_stationary` | 579 | theorem | VarOK + cited `HilbertIntegrated` | DEGENERATE | `varOK_degenerate`; `d_stealth_stationary`, `hilbertIntegrated_zero'` | the cited premise holds for the zero functional |
| 43 | `pd_contAt_of_contDiffOn` | 595 | lemma | U open, C^1 on U, y ∈ U | WITNESSED | `w_pd_contAt_of_contDiffOn` | |
| 44 | `pd_smooth` | 603 | lemma | f analytic (no support) | WITNESSED | `w_pd_smooth` (coordinate) | SC1: not rigid here |
| 45 | `pd_cont` | 609 | lemma | f analytic (no support) | WITNESSED | `w_pd_cont` | SC1: not rigid here |
| 46 | `gi_contDiffOn` | 612 | lemma | none | NO HYPOTHESES | `w_gi_contDiffOn` | |
| 47 | `Jp_cont` | 641 | lemma | VarOK, p.2 ∈ D6 | DEGENERATE | `varOK_degenerate`; `d_Jp_cont` | |
| 48 | `window` | 680 | lemma | VarOK | DEGENERATE | `varOK_degenerate`; `d_window` | |
| 49 | `abs_add_five` | 703 | lemma | none | NO HYPOTHESES | `w_abs_add_five` | |
| 50 | `Ldens_line` | 715 | lemma | j.P = 0, j.dP = 0 | WITNESSED | `w_Ldens_line` (j00, k1) | |
| 51 | `q_line` | 739 | lemma | none | NO HYPOTHESES | `w_q_line` | |
| 52 | `sqrt_sub_one_le` | 744 | lemma | 0 ≤ y | PARAMETERS ONLY | `w_sqrt_sub_one_le` (y = 2) | |
| 53 | `small_W` | 751 | lemma | W'(0) = 0, W 0 = 0 | WITNESSED | `w_small_W` (x^2) | |
| 54 | `small_F` | 760 | lemma | F'(0) = dF0, F 0 = 0 | WITNESSED | `w_small_F` (x) | |
| 55 | `carriers_cont` | 777 | lemma | VarOK, p in D6, det < 0, q > 0 | DEGENERATE | `varOK_degenerate`; `d_carriers_cont` | |
| 56 | `lip_bound` | 834 | lemma | VarOK + W, F | DEGENERATE | `varOK_degenerate`; `d_lip_bound` | |
| 57 | `jline_off` | 957 | lemma | VarOK, x ∉ K | DEGENERATE | `varOK_degenerate`; `d_jline_off` | |
| 58 | `Phi_zero` | 974 | lemma | W 0 = 0, F 0 = 0 | WITNESSED | `w_Phi_zero` (δ1, x^2, x) | |
| 59 | `Phi_off` | 983 | lemma | VarOK, x ∉ K | DEGENERATE | `varOK_degenerate`; `d_Phi_off` | |
| 60 | `Dfv_eq` | 992 | lemma | VarOK + W, F | DEGENERATE | `varOK_degenerate`; `d_Dfv_eq` | |
| 61 | `Dfv_cont` | 1004 | lemma | VarOK + W, F | DEGENERATE | `varOK_degenerate`; `d_Dfv_cont` | |
| 62 | `Phi_hasDeriv` | 1010 | lemma | VarOK + W, F | DEGENERATE | `varOK_degenerate`; `d_Phi_hasDeriv` | |
| 63 | `Phi_cont` | 1025 | lemma | VarOK + window on K | DEGENERATE | `varOK_degenerate`; `d_Phi_cont` | |
| 64 | `action_hasDeriv` | 1047 | theorem | VarOK + W, F | DEGENERATE | `varOK_degenerate`; `d_action_hasDeriv` | |
| 65 | `stealth_action_stationary` | 1088 | theorem | VarOK + cited `HilbertIntegrated` | DEGENERATE | `varOK_degenerate`; `d_stealth_action_stationary` | |

A7 counts: DEGENERATE 22 (every theorem that takes `VarOK`, as expected), WITNESSED 33, NO HYPOTHESES 7, PARAMETERS
ONLY 3. Control result: as expected, Lean-proved.

### HIL1 and the masters

| # | name | declaration (file:line) | kind | hypotheses (short) | verdict | Lean witness / proof | note |
|---|---|---|---|---|---|---|---|
| 66 | `HIL1.hilbert_variation` | `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Main.lean:146` | theorem | Background U Gf, Variation U dG Kc | WITNESSED | `w_hilbert_variation` (hole background `giS 1 1 0` on `D6 (US 1 0)`, `bumpVar` ≠ 0); `w_hilbert_variation_flat` | control: as expected |
| 67 | `HIL1.total_action_stationary` | `HIL1_SdS.lean:173` | theorem | s^2 = 1; W, F continuous, W'(0) = 0, W 0 = F 0 = 0; VarOKs; symmetric δ.G | WITNESSED | `w_total_action_stationary` (W = x^2, F = x, `W2_ne`, `F1_ne`; `bumpVar`, `bumpVar_ne`) | control: as expected; `D6_US_nonempty`, `w_varOKs_nontrivial` |
| 68 | `HIL1.gravity_certified_from_action` | `HIL1_Cert.lean:175` | theorem | P : GravPremisesA | WITNESSED | `w_gravity_certified_from_action_lawOn` (W = F = x - log(1+x) ≠ 0, mu_K = gamma = 1, on each footing); `w_gcw1_models` | control: as expected; premise fields listed below |
| 69 | `GRAVCERT.gravity_certified` | `closure_2026_12_11/GCW1_gravity_certificate_witness/gravcert_src/GRAVCERT.lean:302` | theorem | P : GravPremises | WITNESSED | `w_gravity_certified_lawOn` (law on, Lambda = 1/10, mu_K = gamma = 1); `w_gcw1_models` (GCW1 W1, W5) | `hilbert` is labelled cited, but as stated it only names ELgrav (GCW1 `hilbert_canon` is `rfl`); HIL1 C4 derives it |
| 70 | `FPC1Full.full_chain` | `closure_2026_12_10/FPC1_first_principles_chain/FPC1_FULL.lean:273` | theorem | F : FullPremises | WITNESSED | `w_full_chain` (A16 `fullWitness`, X = 541/100, B0 = 1 > 0); `FPC1Full.full_chain_nonvacuous` | |

Model check: every model above is a term of the premise structure built in Lean (`HIL1.mkGravA`, `GCW1.mkGrav`,
`FPC1Full.fullWitness` over `FPC1FS.static_consistent`), so every field is met by construction and the build checks
it. The FPC1 model has rho = 1, C = Lambda = 0, m = 1/2, clock = A6's `f0` (non-constant fields), dPhi := the
constructed g (so `noSlip` holds by `rfl`), the A13 dust + Lambda background on (tb, inf), tb < 0.

### Bare-assumption premise fields of the masters (Prop fields with no derivation inside the structure)

All are fields of `GRAVCERT.GravPremises` (and of `HIL1.GravPremisesA`, with `hilbert` replaced by `eld`). Tag = the
record's own ledger label.

Core (`closure_2026_12_10/FPC1_first_principles_chain/FPC1.lean:215`):
- `hG : 0 < G` — sign (measured datum)
- `hc : 0 < c` — sign
- `hH0 : 0 < H0` — sign
- `hΩΛ : 0 < ΩΛ` — sign
- `X_nonneg : 0 ≤ X` — sign
- `Lstar_pos : 0 < Lstar` — sign
- `a0_pos : 0 < a0` — sign
- `Fq_cont : ContinuousOn Fq (Ici 0)` — regularity (POSTULATE, AQUAL class)
- `Fq_zero : Fq 0 = 0` — normalisation (POSTULATE, AQUAL class)
- `Fq_deriv : ∀ s > 0, HasDerivAt Fq (μq (sqrt s)) s` — POSTULATE (AQUAL class)
- `cap : CapPrinciple μq a0` — POSTULATE (cap principle 1/g_d = 1/g + 1/a0)

FirstPrinciples (`FPC1.lean:249`):
- `X_measured : X = 541/100` — MEASURED (fitted value, read as free)
- `vac : VacuumSourced a0 G (rhoFoot …) c` — POSTULATE (vacuum principle; gives kappa = 1/2)

StaticPremises (`FPC1_FS.lean:41`):
- `ρ_cont : Continuous ρ` — regularity
- `ρ_nonneg` — positivity
- `ρ_supp : SuppAtZero ρ` — regularity
- `noSlip : P12NoSlip (deriv (phiOf …)) dΦ` — CITED STEP (P12 no slip)
- `m_pos : 0 < m` — RULE (screen key)
- `m_lt_one : m < 1` — RULE (screen key)
- `clock_smooth : SmF clock` — regularity

FullPremises (`FPC1_FULL.lean:45`):
- `I_open`, `I_conn`, `zero_mem` — existence / regularity of the time set
- `a_pos`, `da`, `da'`, `dρL` — existence / regularity of the background
- `a_zero : a 0 = 1` — normalisation
- `B0_pos : 0 < B0` — MEASURED sign
- `baryons : ∀ t ∈ I, nb t * a t ^ 3 = B0` — PRINCIPLE (baryon conservation)
- `dtau`, `dv` — regularity of the clock
- `μc_pos : 0 < μc` — PRINCIPLE (stiffness sign)
- `clock_eq` — PRINCIPLE (the clock's reduced-action equation; the reduction itself is cited, not a field)
- `share0` — MEASURED initial condition (charge = X B0)
- `efe` — PRINCIPLE (Einstein's equation on flat FRW, with the clock's stiff remainder DROPPED, as the record says)

GravPremises (`GRAVCERT.lean:46`):
- `Mbh_pos`, `Lam_nonneg`, `muK_nonneg` — signs
- `s_sq : s ^ 2 = 1` — RULE
- `W_deriv`, `W_zero`, `F_deriv`, `F_zero` — RULE (law functions at 0)
- `hilbert : HilbertVariationAll s Mbh Lam (4πG) ELgrav` — CITED (Carroll 4.66); as stated it is the definition of
  ELgrav on `D6 Uall` (GCW1 `hilbert_canon`, `hilbert_unique_on_chart`)

GravPremisesA (`HIL1_Cert.lean:131`): the same minus `hilbert`, plus
- `eld : IsELDensity (D6 Uall) Lam (4πG) (giS s Mbh Lam) ELgrav` — an identification of ELgrav with the Lean-defined
  action's Euler-Lagrange density; not cited (met in the model by `isELDensity_einstein`).

Content-bearing assumptions (beyond signs, regularity, normalisation): `cap`, `Fq_deriv` (AQUAL class), `vac`,
`X_measured`, `noSlip`, `baryons`, `clock_eq`, `share0`, `efe`, `hilbert` (GRAVCERT only) / `eld` (HIL1 only).

## Findings outside `BHS1/Stationary.lean`

- **`BHS1H.A7.VarOK`** (`fable_independent_2026/lean_2026/BHS1/H/Stationary.lean:384`, copy of A7 with a wider
  `US = {0 < r, fS < 1}`): same class definition (`ContDiff ℝ ⊤` + compact support in `D6 (US M Lam)`, origin
  excluded). DEGENERATE, Lean proof `NVA1.D.varOKH_trivial` (with `varOKH_field_zero`); the zero variation is admissible
  (`varOKH_zero_mem`). Every theorem of the copy that takes `VarOK` (the same 22 as above) is DEGENERATE by it.
- **`BHS1H.A9.stationary_on_wide_domain`** (`BHS1/H/Interior.lean:129`): takes `hok : BHS1H.A7.VarOK M Lam δ Ksupp`
  and the cited `HilbertIntegrated`. DEGENERATE, Lean proof `varOKH_trivial`; applied at its only admissible element
  in `d_stationary_on_wide_domain`; the cited premise holds for the zero functional (`hilbertIntegratedH_zero`). It is
  not cited in the spine by name; DRV1 A20's axiom file prints `BHS1H.A7.stealth_action_stationary`
  (`closure_2026_12_10/DRV1_derivation_spine/drv1_a20_axioms.lean:11`) and `BHS1_A9_Axioms.lean:33` prints this one.

No EMPTY finding. No other DEGENERATE finding.

## SC1: the top of the smoothness scale, whole record

Scanned: 856 `.lean` files (`fable_independent_2026/lean_2026/` without `.lake`, `closure_2026_12_10/`,
`closure_2026_12_11/`) for `ContDiff(On|At|WithinAt) ℝ ⊤`, `ContMDiff`, `(⊤ : WithTop ℕ∞)`, `n := ⊤`, `ω`,
`Analytic(On|At|OnNhd)`, `le_top` with `ContDiff`.

| # | file:line | form | hypothesis / conclusion | combined with | rigid | Lean |
|---|---|---|---|---|---|---|
| 1 | `BHS1/Stationary.lean:385-388` | `VarOK.cG/cT/cP/cl : ContDiff ℝ ⊤` | hypothesis (class) | compact support in `D6 (US M Lam)` | RIGID: class = {0} | `varOK_degenerate`, `varOK_zero_mem` |
| 2 | `BHS1/Stationary.lean:427` (`:435` `of_le le_top` in proof) | `Jfl_contDiffOn` hP | hypothesis | none in the lemma | not rigid | `w_Jfl_contDiffOn` (constant 1) |
| 3 | `BHS1/Stationary.lean:603` | `pd_smooth` | hypothesis and conclusion | none | not rigid | `w_pd_smooth` (coordinate) |
| 4 | `BHS1/Stationary.lean:609` | `pd_cont` | hypothesis | none | not rigid | `w_pd_cont` |
| 5 | `BHS1/H/Stationary.lean:385-388` | `BHS1H.A7.VarOK` fields | hypothesis (class) | compact support in `D6 (US M Lam)` | RIGID: class = {0} | `varOKH_trivial`, `varOKH_zero_mem` |
| 6 | `BHS1/H/Stationary.lean:427, 435, 603, 609` | as 2-4 | hypothesis | none | not rigid | same statements as 2-4 (exempt file; no separate witness) |
| 7 | `BHS1/H/Interior.lean:131` | uses `BHS1H.A7.VarOK` (no literal ⊤) | hypothesis | as 5 | RIGID | `d_stationary_on_wide_domain`, `varOKH_trivial` |
| 8 | `closure_2026_12_11/SPINE4_lean_foundations/S18/PGHorizon.lean:50, 52` | `ContDiffAt ℝ ⊤ (vS …)` | conclusion (and a `have`) | — | n/a | true conclusion (vS analytic off r = 0, w > 0) |
| 9 | `closure_2026_12_11/HIL1_hilbert_variation/HIL1_Vacuity.lean:19, 21` | `varOK_field_zero` hf; `AnalyticOnNhd` | hypothesis by design (the triviality proof itself); `have` | compact support | RIGID by design | is the proof |
| 10 | `HIL1_Witness.lean:24`, `HIL1_Flat.lean:42` | `exists_contDiff_tsupport_subset (n := ⊤)` | n/a | — | n/a | Mathlib's `n : ℕ∞`: ⊤ is the SMOOTH level (`#check` in scratch) |
| 11 | `HIL1_hilbert_variation/twins/HIL1_T4.lean:8` | `ContDiff ℝ (⊤ : WithTop ℕ∞)` | conclusion of a twin built to fail | compact support | n/a | twin |
| 12 | `HIL1_Matter.lean:7, 13, 16` | comments | — | — | — | — |
| 13 | `ELV1/Variation3.lean:230`, `ELV1/Domain3.lean:182`, `SOB1/NirFlux.lean:290`, `SOB1/H2loc.lean:448` | `hg.of_le (… le_top)` | hg is the test function supplied by Mathlib's `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`, `ContDiff ℝ ↑(⊤ : ℕ∞)` | — | n/a | SMOOTH level (`#check`); not a record hypothesis |
| 14 | `ALPHA_Q1_ds4_fermion_Gf_small_mass.lean:58` (+ `_MUTATE`) | `AnalyticAt ℂ Complex.Gamma 1` | `have` (proved) | — | n/a | — |
| 15 | `BHS1/Stationary.lean:422` `vS_contDiffAt {n : WithTop ℕ∞}` | conclusion at every level incl. ω | conclusion | — | n/a | — |
| 16 | `ω` as an identifier | frequency / phase variable, not a smoothness index: `I24_c2_channel_phantom.lean` (37), `KM_khronon_momentum.lean` (42), `MAGNETIZED_TORUS_3.lean` (33), `SPINE4_lean_foundations/S12d/MovingSource.lean` (14), `QX1_closure_chain(_MUTATE).lean` (5+5), `TORUS_WILSON(_MUTATE).lean` (5+3), `XC2_wellposedness_certificates.lean` (6), `V3_PICTURE_2026_10_23.lean` (3), `A83/BlockA.lean` (3), `EQB_S4_kernel_cut(_MUTATE).lean` (2+2), `CFG767_clock_gap.lean`, `A83.lean`, `CV2_covariant_reduction_certificates.lean`, `I25_chk_universal_coupling.lean` (1 each) | — | — | n/a | — |

No `ContMDiff`, no `AnalyticOn`/`AnalyticOnNhd` hypothesis, no other `ContDiff … ⊤` hypothesis in the record. The
only rigid classes are the two `VarOK` copies.

## SC4: hypothesis sets that might contradict each other

Candidates came from (a) every theorem with five or more hypotheses in the part-D lanes (BHS1, BHS1/H, BHR1, HCK1,
HIL1, GCW1, GRAVCERT); (b) a whole-record script flagging statements that put `=` and `≠`/`<` on the same symbol and
value, or `∀ x, f x = c` with integrability / limits; (c) every `exfalso` / `absurd` / `nomatch`; (d) every theorem
whose conclusion is `False`.

| # | theorem (file:line) | candidate because | outcome | Lean |
|---|---|---|---|---|
| 1 | `HCK1.held_obstruction` (`HCK1.lean:126`) | A ≠ 0 with 2kmvA = 0 | satisfiable | `w_held_obstruction` |
| 2 | `HCK1A1.N1_no_go` (`HCK1_A1.lean:90`) | 5 hypotheses | satisfiable, non-zero stresses | `w_N1_no_go` |
| 3 | `HCK1A1.N2_no_go_D1` (`HCK1_A1.lean:99`) | 7 hypotheses | satisfiable | `sc4_N2_no_go_D1` |
| 4 | `HCK1A3.L1_no_unique` (`HCK1_A3.lean:15`) | self-consistency pair | satisfiable | `sc4_L1_no_unique` |
| 5 | `HCK1A4.N1_Qlt1_Pi_pos` (`HCK1_A4.lean:10`) | 5 hypotheses, Q < 1 with an equation | satisfiable | `sc4_N1_Qlt1_Pi_pos` |
| 6 | `BHS1.interface_step`, `shell_cost`, `held_rhs_neg` (`BHS1/Stiff.lean:57, 70, 50`) | 5-6 hypotheses, f R = 0 with f' < 0 | satisfiable | `w_stiff_*` |
| 7 | `BHS1.junction_sign` (`BHS1/Motion.lean:91`) | 6 hypotheses | satisfiable | `sc4_junction_sign` |
| 8 | `BHS1.A5.stealth_covariant`, `stealth_solves_A_covariant` (`BHS1/Covariant.lean:407, 433`) | 5 hypotheses; named premise | satisfiable (premise with SolvesA := True) | `sc4_stealth_covariant`, `sc4_stealth_solves_A_covariant` |
| 9 | `BHS1H.A9.stealth_at_horizon`, `stealth_inside` (`BHS1/H/Interior.lean:112, 120`) | 8 hypotheses incl. fS = 0 / fS < 0 | satisfiable (r = 2, r = 1; M = 1, Lambda = 0) | `sc4_stealth_at_horizon`, `sc4_stealth_inside` |
| 10 | `BHS1H.A9.stationary_on_wide_domain` (`BHS1/H/Interior.lean:129`) | 9 hypotheses incl. VarOK | satisfiable only at the zero variation (DEGENERATE, not EMPTY) | `d_stationary_on_wide_domain`, `varOKH_trivial` |
| 11 | `BHS1.A7.carriers_cont` (`BHS1/Stationary.lean:777`; copy in `H/`, `HIL1_Matter.lean:255`) | 7 hypotheses | satisfiable (A7: only at zero) | `d_carriers_cont` |
| 12 | `BHR1.rinfl_over_rM_sq`, `dS_over_U` (`DRV1/BHR1.lean:69, 105`) | 5-6 hypotheses | satisfiable | `sc4_bhr1` |
| 13 | `HIL1.jacobi_trace`, `pal_ii`, `palatini_alg` (`HIL1_Alg.lean:87, 145, 170`) | 5-6 hypotheses | satisfiable (Minkowski, non-zero dg / Gamma / A / dA) | `sc4_jacobi_trace`, `sc4_pal_ii`, `sc4_palatini_alg` |
| 14 | `GRAVCERT.Horizon.stealth_covariant_all`, `stealth_solves_A_hilbert_all`, `s18_chart` (`GRAVCERT_Horizon.lean:137, 214, 231`) | 5-7 hypotheses | satisfiable | `sc4_stealth_covariant_all`, `sc4_stealth_solves_A_hilbert_all`, `sc4_s18_chart` |
| 15 | `GCW1.bh_extension_free` (`GCW1.lean:84`) | 6 hypotheses | satisfiable (law on) | `sc4_bh_extension_free` |
| 16 | `KoideGap.two_level_Q` (`KOIDE_GAP.lean:54`) | a3 = 0 ∨ a3 = m with a sum ≠ 0 | satisfiable | `sc4_two_level_Q` |
| 17 | `M3D.eps_over_m2_of_v` (`FP_dark_sector_kick_splitting.lean:66`) | v2 = … and v2 < 2 | satisfiable | `sc4_eps_over_m2_of_v` |
| 18 | `DRV1.MS.not_unique_at_window` (`DRV1/MassShift.lean:241`) | e ≠ 0, l e = 0, eigen-relation | satisfiable | `sc4_not_unique_at_window` |
| 19 | `w_zero_of_f_zero`, `dust_background_has_pressure_response` (`H047_noether_charge_clustering.lean:212, 229`) | fK u = 0 with rhoOf u = 2u^2 mu2 u - fK u ≠ 0 | satisfiable at a root of fK in [1, 2] | `sc4_dust_background`, `fK_root` |
| 20 | `DJN1.switch_on`, `switch_on_carrier` (`closure_2026_12_10/DJN1_dynamic_join/DJN1.lean:782, 798`) | ∫N = 0 at t1 and ≠ 0 at t2, with ELth = 0 on a box | NOT DECIDED: the pair concerns different times (no contradiction after one unfolding), but no Lean instance was built (needs a field solving DJN1's ELth on a box with a charge change) | — |
| 21 | `FPC1A5.L3_law` (`FPC1_A5.lean:248`) | flagged by the script (bound variable r with = and ≠), 8 hypotheses | NOT DECIDED: on reading, no pair on one quantity; no Lean instance built (outside part D) | — |
| 22 | by design, conclusion `False` (the record's proof is the Lean proof of False): `BHS1.no_join`, `BHS1.drain_saturates` (`BHS1/Join.lean:47, 78`), `GRAVCERT.Horizon.held_clock_no_regular_extension` (`GRAVCERT_Horizon.lean:280`), `FPC1A13.no_pos_left`, `no_neg_right`, `no_global_negLambda`, `no_global_matter_nonnegLambda` (`FPC1_A13.lean:672, 687, 715, 743`), `STV1.no_velocity_key`, `brief_reading_empty` (`STV1.lean:88, 130`), `FDP1A1.inward_needs_gain`, `SPINE3.synth2_no_go`, `SPINE3.pair_inconsistent`, `FINAL12.tradeoff_cap_conflict`, `QX5.mono_dead`, `anti_dead`, `QX12.baro_nogo`, `QX6.route1_no_window`, `SV5.switch_no_window`, `Mondlean.yukawa_no_window`, `single_metric_uniform_dark_fraction_fails`, `CFG44_B2.no_universal_eos`; plus 4 in `_MUTATE` twins and `isotropic_removal_empty` in `TemporalSeparation_SKELETON_uncompiled.lean` (not compiled) | no-go statements | EMPTY by design; not defects | the record theorems |
| 23 | screened out after reading: `KAPPA_LOGIC.half_not_derivable` (no hypotheses; κ = 1/2 and κ ≠ 1/2 in two separate existentials), `FPC1A5.L5_aqual_iff_cold`, `DJN1` pair as in 20 | script artifacts | not candidates | — |

(c) `exfalso` / `absurd` / `nomatch`: about 140 occurrences; every one closes a branch of a case split (an `iff`
direction, an `∨` case, a `by_contra`); none opens a proof on the full hypothesis set, except the uncompiled skeleton
of row 22.

Not examined in Lean (whole-record theorems with nine or more hypotheses outside the part-D lanes, listed by the
script): `QX4_udg.host_mass_lower`, `LEPTON_CHAIN_2.tm1_cp_large`, `tm1_jarlskog_floor`, `I01_bhstar_wave.xpr_invariant`,
`CFG43_slab_column_bound.slab_column_bound(_strict)`, `I12_bhstar_dial.photosphere_gravity`, `gamma_readout`,
`ALPHA_F_Q3_flux_couplings.ss_dictionary`, `I02_bhstar_ceiling.S5_bound`, `ceiling_unstable`,
`LEPTON_CHAIN.tm1_octant_decides_delta`, `mlight_scaling`, `FP_dark_sector_kick_splitting.trigger_scaling`,
`trigger_exponent_four`, `I08_bhstar_quartic_fp.quartic_constant`, `EQB_S8_pair_estimator.pair_estimator_observables`,
`polygon`, `I03_bhstar_regime.regime_invariant`, `ELV1/FRW.a0_varies`, `ELV1/Radial.law_of_stationary`,
`ChainCert/Exchange.exch_static_reaction`, `ChainCert/A0Numeric.a0num_interval`, `ChainCert/CalibrationWall.T2a_P2_injective`,
`T2e_injective_of_strictConvex`, `T2e_nuMono_injective`, `SOB1/R3.unbounded_below`, `EGR1.dispersion_from_linear_relations`,
`dispersion_complex`, `V4K1.pdbi_depth_bound`, `FPC1A12.jeans_derived`, `FPC1A14.total_density_I`,
`exact_content_remainder_I`, `FPC1A10.total_density`, `exact_content_remainder`, `DBI1.core` (and one control twin).
Those cited by the spine are in parts A1-C.

SC4 counts: candidates decided satisfiable in Lean 30 theorems (rows 1-19), of which 2 only at a degenerate element
(rows 10, 11); by-design EMPTY no-go theorems 26 (record proofs); NOT DECIDED 3 theorems (rows 20, 21); new EMPTY
finding 0.

## Counts

- Job 1 (18 theorem rows incl. the module's 8): PARAMETERS ONLY 12, WITNESSED 2, NO HYPOTHESES 4; DEGENERATE 0,
  EMPTY 0, CONDITIONAL ON AN OPEN ITEM 0, NOT DECIDED 0; ROW TEXT TO CHECK 0.
- Job 2 (70 rows): DEGENERATE 22 (all in `BHS1/Stationary.lean`, as expected), WITNESSED 38, NO HYPOTHESES 7,
  PARAMETERS ONLY 3; NOT DECIDED 0.
- Findings outside `BHS1/Stationary.lean`: DEGENERATE — the copy class `BHS1H.A7.VarOK` (its 22 theorems) and
  `BHS1H.A9.stationary_on_wide_domain`; none of them is among the 11 part-D names; EMPTY 0.
- Controls: A7's `VarOK` theorems DEGENERATE by Lean proof; HIL1's three theorems WITNESSED with non-zero variation
  and non-zero W, F.

## Files read

`FROZEN_CRITERIA.md`, `NVA1_INPUT_LIST.txt` (part D); `DRV1_derivation_spine/SPINE.md` (rows S12d, S18, C1-C3, HCK1
lines, A20 lines; read-only); `DRV1/BHR1.lean` and `closure_2026_12_10/BHR1_black_hole_relations/BHR1.lean`
(identical, `diff`); `BHS1/FarZone.lean`, `Stealth.lean`, `Stiff.lean`, `Stationary.lean`, `Variations.lean` (parts),
`Covariant.lean` (parts), `Motion.lean`, `Join.lean` (statements); `BHS1/H/Bifurcation.lean`, `H/Stationary.lean`
(`diff` against `BHS1/Stationary.lean`: namespace, imports, one proof line), `H/Interior.lean`, `H/Variations.lean`
(D6); `HCK1_held_clock_p18/HCK1.lean`, `HCK1_A1.lean`, `HCK1_A3.lean`, `HCK1_A4.lean`; `HIL1_hilbert_variation/`
`VERDICT.md`, `HIL1_Vacuity.lean`, `HIL1_Defs.lean`, `HIL1_SdS.lean`, `HIL1_Matter.lean`, `HIL1_Main.lean` (parts),
`HIL1_Witness.lean`, `HIL1_Cert.lean`, `HIL1_Alg.lean` (statements); `GCW1.lean`; `gravcert_src/GRAVCERT.lean`
(premises, master), `GRAVCERT_Horizon.lean` (parts); `FPC1_first_principles_chain/FPC1.lean` (Core, FirstPrinciples),
`FPC1_FS.lean`, `FPC1_FULL.lean`, `FPC1_A6.lean` (f0, SmF), `FPC1_A5.lean` (statements); `KOIDE_GAP.lean`,
`FP_dark_sector_kick_splitting.lean`, `DRV1/MassShift.lean`, `H047_noether_charge_clustering.lean` (statements);
`DJN1/DJN1.lean` (statements); statement lines reported by the SC1 / SC4 scans across the record.

Byte-identity with origin was not checked (no git commands in this part). None of the files above is in the session's
list of locally modified files, which does include `fable_independent_2026/lean_2026/lakefile.toml` (not read; the
lake environment supplies the build path).
