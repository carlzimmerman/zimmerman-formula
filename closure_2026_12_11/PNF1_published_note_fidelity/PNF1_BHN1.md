# PNF1 part BHN1 — does the black-hole note say what the Lean says?

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

Criteria: `closure_2026_12_11/PNF1_published_note_fidelity/FROZEN_CRITERIA.md`. One reader, working alone.

## Input read

| file | SHA-256 |
|---|---|
| `closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_black_hole_note_2026.tex` (293 lines) | `4c6aacf87ee4064041ba28c94972c8e0ff7e7cc206686f3798e8447c7951686d` |
| `closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_facts_macros.tex` | `c0b18150a44b489b79d86b82a94ee5ae091270594443b080f4dfa5e54d3867e7` |

Kit pin: ea13aed406. Lean read: `fable_independent_2026/lean_2026/BHS1/Covariant.lean` (A5, namespace `BHS1.A5`),
`BHS1/Variations.lean` (A6, `BHS1.A6`), `BHS1/Stationary.lean` (A7 and A8's premise, `BHS1.A7`),
`BHS1_A7_MUTATE.lean`. `git diff ea13aed406 origin/main` on the three BHS1 files is empty: the statements read are
the statements at the pin. A7's own commit (56140c1d83) was read once for the table row on symmetry (entry 51).
Later results read for the headline: HIL1 (`closure_2026_12_11/HIL1_hilbert_variation/`), FEQ1
(`closure_2026_12_11/FEQ1_field_equations/`), BHW1 (`closure_2026_12_11/BHW1_hole_wide_chart/`), NVA1
(`closure_2026_12_11/NVA1_nonvacuity_audit/NVA1_D.md`).

## The class behind every VarOK entry (read from source)

`BHS1.A7.VarOK M Lam δ K` (`BHS1/Stationary.lean:384`): every field of δ (δ.G a b, δ.T, δ.P c, δ.lam) is
`ContDiff ℝ ⊤` (in this Mathlib the analytic level, not C^∞), K is compact, K ⊆ `D6 (US M Lam)` (r > 0,
0 < f < 1, sin θ > 0), and every field's `tsupport` lies in K. An analytic function on R^4 that vanishes on the
open, non-empty complement of K is zero, so the class holds only the zero variation: `HIL1.varOK_trivial`
(= `NVA1.D.varOK_degenerate`). `HilbertIntegrated s M Lam K dSgrav` (`:572`) quantifies over `VarOK` with `hsym`;
it holds for the zero functional (`HIL1.hilbertIntegrated_zero`) and constrains `dSgrav` only at the zero variation.
NVA1 grades the 22 declarations of the file that take `VarOK` DEGENERATE.

The note defines its admissible variations as smooth (C^∞) at lines 159-160 and uses "admissible" in that sense
everywhere after; it never states that the Lean class is the analytic level or that it holds only zero.

## Entries

Line numbers are those of the .tex. "§2" etc. are the note's sections. Lean lines are at the pin.

| # | line | claim (note's words, short) | Lean declaration(s), file:line | Lean statement in brief | verdict | gap or note | NVA1 |
|---|---|---|---|---|---|---|---|
| 1 | 11, 16 | Title: "A Machine-Checked Stealth Schwarzschild-de Sitter Solution of a Khronon-Flux Action, Modulo the Hilbert Variation" | `BHS1.A6.stealth_solves_A_hilbert` Variations.lean:644; `HilbertVariation` :632 | s^2 = 1, W'(0) = 0, W(0) = F(0) = 0, F differentiable at 0, pointwise premise ELgrav = sqrt(-g)(G+Λg)/(4K) on D6 ⇒ `SolvesA`: on D6, ELgrav + ELg = 0, ELT = 0, ELP = 0, ELlam = 0 | FAITHFUL | Read as "solves the Euler-Lagrange equations of (A) modulo the pointwise Hilbert variation", A6 carries it with no `VarOK`. Read as "stationary point of the action" (the note's own reading, line 81 and abstract) it rests on A7 and inherits entry 2's gap. Medium confidence. | not listed (A6 file not in job 2) |
| 2 | 25-28 | Abstract (CONTROL): "makes the action of (A) stationary under every smooth variation of all fields with compact support in the chart domain" | `BHS1.A7.stealth_action_stationary` Stationary.lean:1088 | s^2 = 1, W, F continuous, W'(0) = 0, W(0) = F(0) = 0, F differentiable at 0, `HilbertIntegrated` for an abstract `dSgrav`, `VarOK` δ, `hsym` ⇒ d/dε ∫Phi = 0, dSgrav δ = 0, sum 0 | STRONGER IN PROSE | Main gap: "every smooth variation" vs `VarOK`, which holds only δ = 0. Secondary: symmetric δg^mn (`hsym`) not stated in the abstract (stated in the box and §6); "the action" where Lean has a matter action difference plus an abstract `dSgrav` (stated in §6, abstract says "conditional on one cited statement"). | DEGENERATE (row 65) |
| 3 | 28 | "The explicit geometry ... [is] Lean theorems" | `BHS1.A5.inverse` :110, `Gam_cf` :134, `Ric_cf` :183, `Rs_cf` :198, `Ein_cf` :207, `sds_einstein` :374 | see entries 23-25 | FAITHFUL | no `VarOK` | not listed |
| 4 | 28 | "all matter variations ... are Lean theorems" | A6 `det_line`, `Sg_line`, `mu_*_var`, `var_*`, `W_abs` | pointwise `HasDerivAt` along slot lines (hypotheses in entries 30-33) | FAITHFUL | no `VarOK`; the regularity hypotheses omitted at line 143-145 are entries 31-32 | not listed |
| 5 | 28 | "the chart identity ... [is a] Lean theorem" | `BHS1.A7.chart_identity` :345 | for every `Var` δ with δ.P differentiable, x ∈ D6: Dfv = ELg·δG + ELP·δP + ELlam·δλ + Σ pd_b Jfl_b | FAITHFUL | not on `VarOK` | WITNESSED (row 24) |
| 6 | 28-29 | "the vanishing of the divergence integral ... [is a] Lean theorem" (in the sentence's context: for the smooth variations of line 27) | `BHS1.A7.div_integral_zero` :495 | `VarOK` δ ⇒ ∫ pd_b Jfl_b = 0 | STRONGER IN PROSE | holds only for δ = 0 | DEGENERATE (row 39) |
| 7 | 29 | "the derivative-integral interchange [is a] Lean theorem" | `BHS1.A7.action_hasDeriv` :1047 | `VarOK` δ + W, F hyps ⇒ HasDerivAt (ε ↦ ∫Phi(ε,x)) (∫Dfv) 0 | STRONGER IN PROSE | holds only for δ = 0 | DEGENERATE (row 64) |
| 8 | 29-31 | "One statement is cited, not proved: Hilbert's variation" | `HilbertIntegrated` :572 (hypothesis of entry 2) | a `Prop` taken as hypothesis | FAITHFUL | true at the pin; lifted by `HIL1.hilbert_variation` | — |
| 9 | 32-34 | Limits: chart domain only, r > 0, 0 < f < 1, off the axis; for Λ > 0 between the horizons; horizon and interior not covered | `D (US M Lam)` Covariant.lean:104, :296; `D6` Variations.lean:381 | US = {r > 0, 0 < f < 1}; D: sin θ ≠ 0; D6: sin θ > 0 | FAITHFUL | sin θ > 0 for the matter lemmas is stated at line 115 | — |
| 10 | 35-36 | "Only the background with P = 0 is treated: no perturbations and no stability" | all BHS1 A5-A7 statements | P = 0, λ = 0 throughout | FAITHFUL | | — |
| 11 | 37-38 | Abstract: S18 reads "OPEN under A9" and, in a second reading, "S18-chart PROVED MODULO NAMED CLASSICAL THEOREM" | record grade (DRV1 A19) resting on `stealth_action_stationary` | as entry 2 | STRONGER IN PROSE | a PROVED word whose content (action stationary on the chart) holds in Lean only for δ = 0; record's word, quoted | DEGENERATE (via row 65) |
| 12 | 45-50 | Box: for every s = ±1, M, Λ, μ_K, γ_L, K, every continuous W, F ..., "and every admissible variation, the matter action of (A) has first variation 0 at the stealth hole; and, given HilbertIntegrated, for symmetric δg^mn (hsym) the gravity first variation is 0 and so is the total" | `stealth_action_stationary` :1088 | as entry 2 | STRONGER IN PROSE | "every admissible variation" = smooth (line 159); Lean: δ = 0 only. Hypothesis list on s, K, W, F is exact (no K ≠ 0 in Lean, as the box says). | DEGENERATE (row 65) |
| 13 | 52 | Box: Λ term through (4.65), "proved in Lean as Sg_line" | `BHS1.A6.Sg_line` Variations.lean:67 | det4 G < 0 ⇒ HasDerivAt (ε ↦ Sg(G+εE)) (−½ Sg G Σ gl_nm E_mn) 0 | FAITHFUL | | not listed |
| 14 | 51-53 | Box: cited premise `HilbertIntegrated`, "i.e. Carroll eq. (4.66) for symmetric δg ... and variations of compact support inside the chart domain (a subclass of Carroll's)" | `HilbertIntegrated` :572 | ∀ δ Kset, `VarOK` δ → hsym → dSgrav δ = ∫ Σ Sg·Ein/(4K)·δG | STRONGER IN PROSE | the Lean premise is Carroll (4.66) on the zero variation only; it constrains dSgrav only at δ = 0 (holds for dSgrav = 0, `HIL1.hilbertIntegrated_zero`). "Subclass" is literally true. Medium confidence. | premise of rows 42, 65 |
| 15 | 54-55 | Box: record's grading, Reading 2 "S18-chart PROVED MODULO NAMED CLASSICAL THEOREM" | as entry 11 | as entry 2 | STRONGER IN PROSE | as entry 11 | DEGENERATE (via row 65) |
| 16 | 56-57 | Box: not covered: horizon and interior; perturbations, stability; join to the held clock | — | statements are on D / D6 only, P = 0 | FAITHFUL | | — |
| 17 | 69-73 | every number and record word read by script from one origin commit | — | — | NOT A LEAN CLAIM | | — |
| 18 | 75-79 | "Form B's black hole is Schwarzschild-de Sitter exactly"; "The law does not show on this clock" (record quotes) | — | — | NOT A LEAN CLAIM | record's prose words | — |
| 19 | 80-81 | new content: "a machine-checked statement that it is a stationary point of (A)" | `stealth_action_stationary` :1088 | as entry 2 | STRONGER IN PROSE | stationary point only with respect to δ = 0 | DEGENERATE (row 65) |
| 20 | 89-90, 92-97 | matter density as in the header of `Variations.lean`, eq. (1)-(2) | `BHS1.A6.Ldens` :227, `Jet.Pi` :213, `Jet.Pn` :216 | Sg·[μ²(Q−1)²/(2K) + G^ab P_a A_b − W(K·Pn) − γ F(Π) + λ n^a P_a], Π = G^bc(∂_bP_c − Γ^d_bc P_d) − G^bc P_b A_c | FAITHFUL | | — |
| 21 | 98-100 | W, F continuous, differentiable at 0, W(0) = W'(0) = F(0) = 0 in every theorem below; these zeros make the background density vanish (D46) | `Ldens_P0` :231; `BHS1.A7.Phi_zero` :974 | at P = dP = 0: Ldens = Lmu + Sg(−W 0 − γF 0); Phi(0,x) = 0 when W 0 = F 0 = 0 | FAITHFUL | some theorems need fewer hypotheses (first_var_line does not need W(0) = F(0) = 0) | WITNESSED (row 58) |
| 22 | 101-105 | Ldens an explicit function of the jet; sqrt(-g) from `det4`; g_ab from cofactors (`laplace`, `gl_inverse`); gravity part has no Lean definition | `det4` :37, `Sg` :46, `gl` :48, `laplace` :42, `gl_inverse` :50 | laplace: Σ G_ab cof_cb = δ_ac det4; gl_inverse: det4 ≠ 0 ⇒ Σ G_ab gl_bc = δ_ac | FAITHFUL | | — |
| 23 | 115-121 | chart domain r > 0, 0 < f < 1, sin θ ≠ 0 (matter lemmas sin θ > 0); between the horizons for Λ > 0; nothing proved at the horizon; metric and inverse explicit, `inverse` proved; `pd` = deriv along coordinate lines | `D`, `US`, `inverse` :110, `pd` :30 | inverse: x1 ≠ 0, sin x2 ≠ 0 ⇒ Σ g_ab g^bc = δ_ac | FAITHFUL | | — |
| 24 | 121-126 | Christoffel, Ricci, scalar, E_bc built by these formulas and "proved equal to closed forms for a general C^2 v" | `Gam_cf` :134, `Ric_cf` :183, `Rs_cf` :198, `Ein_cf` :207; `Ric` :94 | U open, r ≠ 0 on U, v has derivative v1 and v1 has derivative v2 at every r ∈ U, x ∈ D U ⇒ object = closed form (Gam_cf: one point, v differentiable there) | WEAKER IN PROSE | Lean asks only twice differentiable (no continuity of v'') on an open set of radii; harmless | not listed |
| 25 | 128 | `sds_einstein`: E_bc = 0 for every b, c on the chart domain, for v as in (3) | `BHS1.A5.sds_einstein` :374 | s^2 = 1, x ∈ D(US M Λ) ⇒ Ein(vS) Λ b c x = 0 | FAITHFUL | s^2 = 1 at line 115 | not listed |
| 26 | 129 | `Q_one`, `Acc_zero`, `sds_free_fall`: with T = x^0, Q = 1 and A_m = 0 | :233, :246, :401 | Q_one: every v, every x; Acc_zero: v differentiable on U, r ≠ 0, x ∈ D U; sds_free_fall: x ∈ D(US) | FAITHFUL | | not listed |
| 27 | 130-131 | `stealth_covariant`: covariant field equations of (A) at P = 0, λ = 0 all vanish, every s, M, Λ, μ_K, γ_L, K ≠ 0 | `BHS1.A5.stealth_covariant` :407 | s^2 = 1, K ≠ 0, W 0 = F 0 = 0, dW 0 = 0 (dF, dW free functions), x ∈ D(US) ⇒ Eg = 0 (16), ET = 0, EP = 0 (4), Elam = 0, Q = 1 | FAITHFUL | "the covariant field equations" are the hand-written Eg, ET, EP, Elam; line 133-134 states their identification with (A)'s EL equations was a named premise | not listed (SC4 row 8: satisfiable) |
| 28 | 133-134 | A5's word "S18: PROVED MODULO CovariantELForm"; "No symmetry reduction, no reduced Lagrangian, no Palais" | `stealth_solves_A_covariant` :433, `CovariantELForm` :428 | premise: (equations on D) → SolvesA, SolvesA an arbitrary Prop | FAITHFUL | the note names the premise and calls it superseded; the premise carries all the content (SolvesA is any Prop) | — |
| 29 | 137-138 | every matter variation is a Mathlib `HasDerivAt` along a slot line ε ↦ Ldens(j + εk) | A6 `var_*`, `jG`, `jT1`, `jP` ... | each slot theorem is a `HasDerivAt` of Ldens along a one-slot line | FAITHFUL | | — |
| 30 | 141-142 | `det_line` (Jacobi) and `Sg_line`: δsqrt(-g) = −½ sqrt(-g) g_nm δg^mn at any jet with det g < 0 | `det_line` :59, `Sg_line` :67 | det_line: no hypothesis; Sg_line: det4 G < 0 | FAITHFUL | | — |
| 31 | 143 | `mu_metric_var`, `mu_clock_var`: the μ_K term's metric and clock variations "at any jet" | `mu_metric_var` :108, `mu_clock_var` :152 | metric: det4 G < 0 and −G^ab T_a T_b > 0; clock: −G^ab T_a T_b > 0 | STRONGER IN PROSE | minor: hypotheses det g < 0 and Q > 0 (timelike clock gradient) not stated; "any jet" in the note means "not only at P = 0" | not listed |
| 32 | 144-145 | `var_G`, `var_dG`, `var_T1`, `var_T2`, `var_P`, `var_dP`, `var_lam`: the derivatives along each slot at P = 0, ∂P = 0 | :244, :254, :262, :271, :328, :355, :279 | var_G: P = dP = 0, det4 < 0, Q² > 0; var_T1: P = dP = 0, Q² > 0; var_P: P = dP = 0, W'(0) = 0, F differentiable at 0; var_dP: P = 0, F differentiable; others P = dP = 0 | STRONGER IN PROSE | minor: det g < 0 and Q > 0 not stated for var_G, var_T1; the W, F hypotheses are covered by line 98-99 | not listed |
| 33 | 146-147 | `W_abs`, `W_sqrt`: ε ↦ W(k|ε|) has derivative 0 at 0 when W'(0) = 0 | :288, :299 | HasDerivAt W 0 0 ⇒ HasDerivAt (ε ↦ W(k|ε|)) 0 0; same for W(K sqrt(ε² c)) | FAITHFUL | | — |
| 34 | 148-151 | EL operators built from the derivatives and chart partials; `ELg_value` = ½ sqrt(-g) g_nm (W(0) + γF(0)); `ELT_zero`, `ELP_zero` (through `div_identity` and free fall), `ELlam_zero` | `ELg` :553 ..., `ELg_value` :581, `ELT_zero` :594, `ELP_zero` :610, `div_identity` :494, `ELlam_zero` :624 | ELg_value on D6; ELT_zero at every x; ELP_zero: W'(0) = 0, F diff., s^2 = 1, x ∈ D6; div_identity: any differentiable v, U open, x ∈ D6 U | FAITHFUL | | — |
| 35 | 152-153 | `stealth_solves_A_hilbert`: with `sds_einstein`, all equations of (A) hold under `HilbertVariation` alone; A6's word "S18: PROVED MODULO HILBERT (literature)" | :644 | as entry 1 | FAITHFUL | pointwise; D41 outside is stated at line 155-156 | — |
| 36 | 155-156 | the integration by parts was left outside Lean at A6 (D41) | — | — | FAITHFUL | | — |
| 37 | 159-161 | CONTROL. "An admissible variation (Var, VarOK) is a family of smooth (C^∞) fields ... whose supports lie in one compact set inside the chart domain" | `BHS1.A7.Var` :309, `VarOK` :384 | `ContDiff ℝ ⊤` (analytic) + compact support in D6 ⇒ only δ = 0 (`HIL1.varOK_trivial`) | STRONGER IN PROSE | the class asks the analytic level, not C^∞, and holds only the zero variation | rigid class (SC1 row 1) |
| 38 | 161-162 | D(x) = derivative at ε = 0 of the matter density along j0(x) + ε k_δ(x) | `BHS1.A7.Dfv` :326, `jline` :128, `kj` :316 | deriv (ε ↦ Ldens(jline (j0 v x) (kj δ x) ε)) 0 | FAITHFUL | definition | — |
| 39 | 164-165 | (a) `first_var_line`: at a base jet with P = ∂P = 0, det g < 0, Q > 0, D is the sum of A6's slot coefficients times the slots, any direction at once | :211 | W'(0) = 0, F diff. at 0, j.P = 0, j.dP = 0, det4 < 0, Q² > 0 ⇒ HasDerivAt (ε ↦ Ldens(jline j k ε)) (Dline j k) 0 | FAITHFUL | | WITNESSED (row 18) |
| 40 | 166-170 | (b) `chart_identity`, eq. (4), J^b = −γF'(0) sqrt(-g) g^bc δP_c | :345, `Jfl` :331, `sg_cong` :334 | for every δ with δ.P differentiable (no support, no class), x ∈ D6, s^2 = 1, W'(0) = 0, F diff. ⇒ eq. (4) with Jfl = −γ dF0 Σ sgcf·δP (= sqrt(-g) g^bc on D6) | FAITHFUL | Lean holds for more than admissible variations; not degenerate | WITNESSED (row 24) |
| 41 | 171-172 | no δT term: at Q = 1 the clock enters only through (Q − 1); the ∂g, ∂T, ∂∂T fluxes vanish on the background | inside `chart_identity` (ELT, var_dG, var_T2 are 0) | as entry 40 | FAITHFUL | | — |
| 42 | 173 | (c) `div_integral_zero`: ∫ ∂_b J^b d^4x = 0 (for the admissible = smooth variations of line 159) | :495 | `VarOK` δ ⇒ ∫ pd_b Jfl_b = 0 | STRONGER IN PROSE | δ = 0 only | DEGENERATE (row 39) |
| 43 | 173-174 | `matter_first_variation_zero`: ∫ D d^4x = 0 | :539 | s^2 = 1, W'(0) = 0, W(0) = 0, F diff., F(0) = 0, `VarOK` δ ⇒ ∫ Dfv = 0 | STRONGER IN PROSE | δ = 0 only | DEGENERATE (row 41) |
| 44 | 175-177 | (d) `action_hasDeriv`: d/dε ∫ L_m(j0 + εk_δ) at 0 = ∫ D, with `window` and `lip_bound` on the compact support | :1047, `window` :680, `lip_bound` :834 | `VarOK` δ + W, F continuous etc. ⇒ HasDerivAt (ε ↦ ∫Phi) (∫Dfv) 0 | STRONGER IN PROSE | δ = 0 only (window and lip_bound also take `VarOK`) | DEGENERATE (rows 64, 48, 56) |
| 45 | 179 | "The frozen guess was MODULO ONE CITED STATEMENT; that guess failed"; A7's word "S18: PROVED MODULO HILBERT (cited, D41 proved)" | entries 42-44 | as above | STRONGER IN PROSE | "D41 proved" holds only for δ = 0; record's word, quoted | DEGENERATE (via rows 39, 41, 64) |
| 46 | 182-187 | "The only statement about gravity is HilbertIntegrated: for every admissible variation with symmetric δg^mn (hsym), δS_grav = ∫ ..." eq. (5) | `HilbertIntegrated` :572 | as entry 14 | STRONGER IN PROSE | "every admissible variation" = smooth; Lean premise is over δ = 0 only | premise of rows 42, 65 |
| 47 | 188-189 | "Lean defines no gravity action, so δS_grav is an abstract function dSgrav ... and the premise is what identifies it" | `HilbertIntegrated`; `dSgrav : Var → ℝ` argument of :579, :1088 | dSgrav arbitrary; premise fixes it only on `VarOK` | STRONGER IN PROSE | first half FAITHFUL; "the premise is what identifies it": the premise identifies dSgrav only at the zero variation (dSgrav = 0 satisfies it) | — |
| 48 | 191-199 | Locator: Carroll's equation numbers, Hilbert 1915 | — | — | NOT A LEAN CLAIM | literature | — |
| 49 | 201-203 | D52: where the equation numbers come from | — | — | NOT A LEAN CLAIM | | — |
| 50 | 211-212 | table, measure and variable: ∫d^4x sqrt(-g) with sqrt(-g) = r² sin θ on the chart; δg^mn on the inverse-metric slot | `Sg_j0` :438 | x1 ≠ 0, sin x2 > 0 ⇒ Sg(j0 v x).G = x1² sin x2 | FAITHFUL | | — |
| 51 | 213 | table, symmetry: A7's premise allowed non-symmetric δg^mn; A8 adds `hsym` (D53) | `HilbertIntegrated` at 56140c1d83 (no hsym) and at the pin (hsym) | as stated | FAITHFUL | read at both commits | — |
| 52 | 214-216 | table, Ricci convention: sign checked by `sds_einstein` with f as in (3): "That is de Sitter with Lam > 0" | `Ric` :94, `sds_einstein` :374 | Ric_bc = ∂_aΓ^a_bc − ∂_cΓ^a_ba + ΓΓ − ΓΓ; Ein = 0 for f = 1 − 2M/r − Λr²/3 | FAITHFUL | the match with Carroll (4.60) is a reading of the literature, not a Lean claim | — |
| 53 | 217-218 | table, Λ: −2Λ sqrt(-g) varied by (4.65), which Lean proves as `Sg_line` | `Sg_line` :67 | as entry 13 | FAITHFUL | | — |
| 54 | 219 | table, normalisation: "both sides times 1/(4K)" | `HilbertIntegrated` :572 | integrand Sg·Ein/(4K)·δG | FAITHFUL | | — |
| 55 | 220-221 | table, variations: "smooth, compact support inside the chart domain (VarOK) against 'vanish at infinity'" — "subclass (premise weaker)" | `VarOK` :384 | analytic level + compact support in D6 = {0} | STRONGER IN PROSE | "smooth" where the class is analytic and holds only zero; "subclass" literally true, but the comparison is presented as a restriction of Carroll's class, not as its trivial member | rigid class |
| 56 | 222 | table, meaning of δS: `dSgrav`, abstract; "this identification is the cited content" | `dSgrav` argument | abstract function | FAITHFUL | | — |
| 57 | 227 | "Nothing in the premise is outside (4.56)-(4.67) together with Lean's own (4.65)" | — | — | NOT A LEAN CLAIM | comparison with the literature | — |
| 58 | 227 | "The matter theorems (a)-(d) are unchanged; they hold for any δG, symmetric or not" | `first_var_line`, `chart_identity`, `div_integral_zero`, `matter_first_variation_zero`, `action_hasDeriv` | (a), (b) for any direction / any δ with δ.P differentiable; (c), (d) only on `VarOK` | STRONGER IN PROSE | (c) and (d) hold only for δ = 0, not "for any δG"; (a), (b) as stated | (a), (b) WITNESSED; (c), (d) DEGENERATE |
| 59 | 227-228 | A8's word "LOCATOR EXACT"; "the frozen guess (EXACT after a symmetry hypothesis) held" | — | — | NOT A LEAN CLAIM | a grade of the literature locator | — |
| 60 | 228 | the word A8 proposed for S18: "PROVED MODULO HILBERT (cited by equation: Carroll gr-qc/9712019 (4.66); D41 proved)" | entries 42-44, 12 | as above | STRONGER IN PROSE | "D41 proved" and the PROVED word rest on the degenerate class | DEGENERATE (via row 65) |
| 61 | 233 | spine word, counts, check "8/8 standard axioms, 0 sorry" | DRV1 A19 build | — | NOT A LEAN CLAIM | counts and build output; outside this lane | — |
| 62 | 234 | Reading 1: S18 "OPEN under A9" | — | — | NOT A LEAN CLAIM | an OPEN grade asserts no proof | — |
| 63 | 235-236 | Reading 2: "S18-chart PROVED MODULO NAMED CLASSICAL THEOREM"; scope "(A)'s action is stationary on the chart domain between the horizons, off the axis, for every gamma_L, Lambda, M, mu_K. The horizon and the interior are not certified." | as entry 11 | as entry 2 | STRONGER IN PROSE | "the action is stationary": in Lean only under δ = 0; domain words are FAITHFUL | DEGENERATE (via row 65) |
| 64 | 245-246 | Limits: chart domain only; "The horizon and the interior are not certified" | `D(US)`, `D6(US)` | as entry 9 | FAITHFUL | true at the pin; lifted by BHW1 | — |
| 65 | 247-249 | no new observable; perturbations OPEN | — | — | NOT A LEAN CLAIM | | — |
| 66 | 250-251 | background only, P = 0; stability not claimed | all statements | P = 0 | FAITHFUL | | — |
| 67 | 252-254 | the law does not act here; join OPEN | — | — | NOT A LEAN CLAIM | | — |
| 68 | 259-261 | cited premise; "The Einstein-Hilbert variation is not formalized here" | — | no Lean gravity action in BHS1 | FAITHFUL | true at the pin; lifted by HIL1 | — |
| 69 | 267-271 | build log, 122 axiom lines all standard (10 for A7), 0 sorryAx | `bhs1_axioms.out` | — | NOT A LEAN CLAIM | build numbers; outside this lane | — |
| 70 | 271-273 | the MUTATE twin restates two claims falsely (flux sign; D without the ∂P term), fails to compile, "so the proofs bite" | `BHS1_A7_MUTATE.lean` `mutB` :23, `mutA` :92 | false versions of `chart_identity` and `first_var_line` | FAITHFUL | the twin bites on (a) and (b), which are not degenerate; no twin tests the `VarOK` theorems (c), (d) or the main theorem, and the note does not say one does | — |

## Counts

| verdict | n | entries |
|---|---|---|
| FAITHFUL | 37 | 1, 3, 4, 5, 8, 9, 10, 13, 16, 20, 21, 22, 23, 25, 26, 27, 28, 29, 30, 33, 34, 35, 36, 38, 39, 40, 41, 50, 51, 52, 53, 54, 56, 64, 66, 68, 70 |
| STRONGER IN PROSE | 21 | 2, 6, 7, 11, 12, 14, 15, 19, 31, 32, 37, 42, 43, 44, 45, 46, 47, 55, 58, 60, 63 (2 and 37 are the control; 31 and 32 minor, omitted regularity hypotheses; the other 17 from the degenerate class) |
| WEAKER IN PROSE | 1 | 24 |
| NOT A LEAN CLAIM | 11 | 17, 18, 48, 49, 57, 59, 61, 62, 65, 67, 69 |
| NOT DECIDED | 0 | — |
| total | 70 | |

Word this part supports for BHN1 (the lead writes the word): **MISMATCHES FOUND: 19** beyond the control entries 2
and 37 (17 from the degenerate class, 2 minor from omitted regularity hypotheses). NOT DECIDED 0 %.

## STRONGER IN PROSE entries, with a corrected sentence and the theorem at origin that now supports it

Smooth class at origin: `HIL1.A7s.VarOKs` (`closure_2026_12_11/HIL1_hilbert_variation/HIL1_Matter.lean:40`, `ContDiff ℝ ∞`,
compact support in D6(US), between the horizons); `FEQ1.MVar` (`FEQ1_Defs.lean:53`, smooth, symmetric δG, compact
support in an open U); `HIL1.varOKs_nontrivial` and BHW1 W4-W6 show these classes are not trivial.

| # | line | corrected sentence (one line, plain) | theorem at origin |
|---|---|---|---|
| 2 (control) | 25-28 | ... makes the action difference of (A) stationary under every smooth variation of all fields with compact support in the chart domain and symmetric metric variation; nothing is cited. | `HIL1.total_action_stationary` (HIL1_SdS.lean:173), `FEQ1.hole_total_stationary` (FEQ1_Hole.lean:134); wide chart `BHW1.wide_total_stationary` (BHW1.lean:217) |
| 6 | 28-29 | ... the vanishing of the divergence integral for every smooth compactly supported variation ... | `HIL1.A7s.div_integral_zero` (HIL1_Matter.lean:114) |
| 7 | 29 | ... and the derivative-integral interchange for every smooth compactly supported variation are Lean theorems. | `HIL1.A7s.action_hasDeriv` (HIL1_Matter.lean:516) |
| 11 | 37-38 | Row S18's grade is DRV1's; the content it grades is now proved on the smooth class (as entry 2). | as entry 2 |
| 12 | 45-50 | ... and every smooth compactly supported variation with symmetric δg^mn, the total action difference (gravity defined in Lean) has derivative 0 at the hole. | `HIL1.total_action_stationary` |
| 14 | 51-53 | Hilbert's variation (Carroll 4.66 with 4.65 and 1/(4K)) is proved in Lean on the chart for smooth compactly supported symmetric variations; Carroll is the textbook source. | `HIL1.hilbert_variation` (HIL1_Main.lean:146), `HIL1.hilbert_sds` (HIL1_SdS.lean:139) |
| 15 | 54-55 | as entry 11 | as entry 2 |
| 19 | 80-81 | ... a machine-checked statement that it is a stationary point of the action difference of (A) under every smooth compactly supported variation (symmetric in δg^mn). | `HIL1.total_action_stationary`; `BHW1.wide_total_stationary` |
| 31 | 143 | `mu_metric_var`, `mu_clock_var`: the μ_K term's metric and clock variations at any jet with det g < 0 and Q > 0. | `BHS1.A6.mu_metric_var`, `mu_clock_var` (unchanged; the sentence only adds the hypotheses) |
| 32 | 144-145 | the derivatives along each slot at P = 0, ∂P = 0 (metric and clock slots: at det g < 0, Q > 0). | `BHS1.A6.var_*` (unchanged) |
| 37 (control) | 159-161 | An admissible variation (`Var`, `VarOKs`) is a family of smooth (C^∞) fields ... (the record's `VarOK` asked the analytic level and held only the zero variation). | `HIL1.A7s.VarOKs`; `HIL1.varOK_trivial` |
| 42 | 173 | (c) `HIL1.A7s.div_integral_zero`: ∫ ∂_bJ^b = 0 for every smooth compactly supported variation. | `HIL1.A7s.div_integral_zero` |
| 43 | 173-174 | `HIL1.A7s.matter_first_variation_zero`: ∫ D = 0 for every such variation. | `HIL1.A7s.matter_first_variation_zero` (HIL1_Matter.lean:158) |
| 44 | 175-177 | (d) `HIL1.A7s.action_hasDeriv`: d/dε ∫ L_m(j0 + εk_δ) at 0 = ∫ D, for every such variation. | `HIL1.A7s.action_hasDeriv` |
| 45 | 179 | A7's word was S18: PROVED MODULO HILBERT (cited, D41 proved); its class held only the zero variation; D41 is proved on the smooth class by HIL1. | `HIL1.A7s.*`, `HIL1.varOK_trivial` |
| 46 | 182-187 | Hilbert's variation, eq. (5), is a Lean theorem for every smooth compactly supported symmetric variation on the chart, with S_grav defined in Lean as an action difference. | `HIL1.hilbert_variation`, `HIL1.hilbert_sds` |
| 47 | 188-189 | Lean defines the gravity action difference dS = S[G + εδG] − S[G] (HIL1), and its derivative is proved, not identified by a premise. | `HIL1.hilbert_variation`; `HIL1.elDensity_unique` |
| 55 | 220-221 | variations: smooth, compact support inside the chart domain (`VarOKs`), a subclass of Carroll's; the record's `VarOK` held only zero. | `HIL1.A7s.VarOKs`, `HIL1.varOKs_nontrivial` (HIL1_SdS.lean:185) |
| 58 | 227 | The matter theorems (a)-(b) hold for any δG, symmetric or not; (c)-(d) hold on the smooth class `VarOKs`, symmetric or not. | `BHS1.A7.first_var_line`, `chart_identity`; `HIL1.A7s.*` |
| 60 | 228 | as entry 45 (A8's proposed word rested on the same class). | as entry 45 |
| 63 | 235-236 | as entry 11; scope: (A)'s action difference is stationary for every smooth compactly supported variation, on the chart between the horizons (and, by BHW1, on the wide chart through the horizon). | `HIL1.total_action_stationary`; `BHW1.wide_total_stationary` |

## Control

The control comes out as known: entry 2 (abstract, lines 25-28) and entry 37 (definition, lines 159-161) are
STRONGER IN PROSE. The gap is the class: the note says smooth (C^∞); `BHS1.A7.VarOK` asks `ContDiff ℝ ⊤`, the analytic
level in the pinned Mathlib, and with compact support inside the chart it holds only the zero variation
(`HIL1.varOK_trivial`). The part is not redone.

## Headline: true as printed today?

Record at origin read: HIL1 (Hilbert's variation on the chart; total stationarity on the smooth class between the
horizons), FEQ1 (general first-variation formula; `hole_total_stationary`), BHW1 (`wide_total_stationary`, r > 0,
f < 1, off the axis, through the black-hole horizon and the interior; W6 shows it is not a statement about zero).

- **Title** ("A Machine-Checked Stealth Schwarzschild-de Sitter Solution of a Khronon-Flux Action, Modulo the Hilbert
  Variation"). True as printed today, in both readings: pointwise through `BHS1.A6.stealth_solves_A_hilbert` (with its
  pointwise premise; HIL1 C2-C3, `HIL1.isELDensity_einstein` and `HIL1.elDensity_unique`, now show the Einstein
  expression it names is the unique Euler-Lagrange density of the Lean-defined gravity action difference); as a stationary
  point through `HIL1.total_action_stationary`. "Modulo the Hilbert Variation" is now more than needed: Hilbert's
  variation is proved on the chart (`HIL1.hilbert_variation`).
- **Abstract, stationarity sentence** (lines 25-28). False as printed at the pin (entry 2). True today, with one
  added hypothesis, through `HIL1.total_action_stationary` (or `FEQ1.hole_total_stationary`): every smooth
  compactly supported variation of all fields in the chart domain, **symmetric δg^mn**, total action difference
  (gravity part defined in Lean), derivative 0; no cited premise. The word "conditional on one cited textbook
  statement" is no longer true of the record's best theorem (it is unconditional on the chart).
- **Abstract, list of Lean theorems** (lines 28-29). True today with the smooth-class versions
  (`HIL1.A7s.div_integral_zero`, `HIL1.A7s.action_hasDeriv`); at the pin, entries 6 and 7 hold only for zero.
- **Abstract, "One statement is cited, not proved: Hilbert's variation"** (lines 29-31). True at the pin; false of
  the record today (`HIL1.hilbert_variation`).
- **Abstract, limits** (lines 32-34). "The horizon and the interior are not covered" is lifted by
  `BHW1.wide_total_stationary` (r > 0, f < 1, off the axis). The rest stand.

### Changes a corrected version needs (title, abstract, limits)

1. Title: drop "Modulo the Hilbert Variation" (or replace by "on the Painlevé-Gullstrand chart"); "Machine-Checked"
   stays.
2. Abstract: "conditional on one cited textbook statement of general relativity" → no cited premise;
   "the action of (A)" → "the action difference of (A)" (Lean defines dS = S[G + εδG] − S[G], not the value);
   add "with symmetric metric variation"; cite `HIL1.total_action_stationary` (chart between the horizons) and
   `BHW1.wide_total_stationary` (wide chart).
3. Abstract: "One statement is cited, not proved: Hilbert's variation ..." → Hilbert's variation is proved on the
   chart (`HIL1.hilbert_variation`); Carroll (4.66) is the textbook statement it reproduces; keep the disclaimer on
   Carroll.
4. Abstract and §8: "the horizon and the interior are not covered" → covered on the Painlevé-Gullstrand chart r > 0,
   f < 1, off the axis (BHW1); still not covered: r = 0, the axis, the bifurcation sphere (not in this chart).
5. §5 and the box: the admissible class is `VarOKs` (C^∞); state that the published version's `VarOK` held only the
   zero variation (`HIL1.varOK_trivial`), as an erratum.
6. §6 and the comparison table: the premise `HilbertIntegrated` is replaced by a theorem; rows "variations" and
   "meaning of δS" change (δS is a Lean-defined action difference, `HIL1.hilbert_sds`).
7. §8 "Cited premise" limit ("The Einstein-Hilbert variation is not formalized here ... Mathlib has no variational
   calculus on Lorentzian manifolds") is lifted for the chart (HIL1); keep "chart statement, dimension 4, no atlas,
   no boundary term" (HIL1's own limits).
8. §4: add the hypotheses det g < 0, Q > 0 to the A6 slot sentences (entries 31, 32).
9. §7 and abstract: DRV1's S18 grade is DRV1's call; a corrected version should print the row as it reads at its
   new pin, not A19's words.

Limits that still stand: P = 0 background only; no perturbations, no stability; stealth = GR's metric, no new
observable; one chart off the axis with r > 0 (matter statements on sin θ > 0); action differences only, no value
of the action; κ = 1/2, 5.41 and L* FITTED; footings never pooled; the gate card; the join to the held clock OPEN.

## Could not decide

Nothing at the NOT DECIDED level. Judgement calls the lead should re-read: entry 1 (title FAITHFUL on the pointwise
reading), entry 14 (box description of the premise, STRONGER at medium confidence: "a subclass of Carroll's" is
literally true of {0}), entries 31-32 (minor, regularity hypotheses), and entries 11, 15, 63 (record grade words
quoted from DRV1, graded STRONGER because the PROVED word's content rests on the degenerate class).
