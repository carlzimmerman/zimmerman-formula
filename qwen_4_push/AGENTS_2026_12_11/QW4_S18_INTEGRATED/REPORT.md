# QW4_S18_INTEGRATED — REPORT

Row S18 of the gravity spine. Lane folder `qwen_4_push/AGENTS_2026_12_11/QW4_S18_INTEGRATED/`.
Criteria `FROZEN_CRITERIA.md` committed alone first (`adb488d709`). Read-only everywhere else.

## Word

**INTEGRATED GRAVITATIONAL FIRST VARIATION DERIVED ON THE ENLARGED PG CHART; A7'S FLUX INTEGRATION AND THE
MATTER FIRST VARIATION EXTENDED TO IT; BIFURCATION EXCLUDED.**

No cited first variation is left in the chain on the enlarged chart: the first variation of the
Einstein-Hilbert action is HIL1's Lean action difference `dS`, and its derivative is proved (not supplied) to
be the (4.66) integral on `D6 (pgRadii M Lam)` with the (4.61) divergence removed by compact support. A7's
`HilbertIntegrated` supplied function is replaced by a theorem at A7's own chart, with the analytic-class trap
stated. The chart's atlas, axis and degenerate-radius exclusions are compiled, the enlarged chart carries an
admissible clock, and BHS1 A10's no-finite-limit theorem is restated as the bifurcation exclusion carried by
the integrated-variation statement.

## What Lean proves (all compiled from source; standard axioms only; zero sorry)

Scope of every statement: the enlarged PG chart `D6 (pgRadii M Lam)` (`r > 0`, `w = 1 - f > 0`,
`sin theta > 0`), which is BHW1's wide chart `D6 (UW M Lam)`.

### Atlas, axis, singular radii, admissible clock (T1)

| theorem | statement |
|---|---|
| `pgRadii_eq_UW`, `pgChart_eq_wide` | `pgRadii M Lam = UW M Lam`; `pgChart M Lam = D6 (UW M Lam)` (BHW1's chart) |
| `isOpen_pgChart` | the chart is open |
| `staticChart_subset_pgChart` | `D6 (US M Lam) ⊆ D6 (pgRadii M Lam)`: the static chart is inside the enlarged one |
| `pgChart_all_positive` | for `M > 0`, `Lam ≥ 0` the radial chart is all of `r > 0` |
| `horizon_in_pgChart`, `interior_in_pgChart` | `f = 0` and `f < 0` points are in the chart |
| `horizon_not_in_staticChart` | a horizon point is NOT in the static chart (the enlargement is strict) |
| `axis_not_in_pgChart` | `sin theta = 0` is excluded |
| `origin_not_in_pgChart` | `r = 0` is excluded |
| `degenerate_radius_not_in_pgChart` | `w = 1 - f = 0` is excluded (the PG shift stops being real) |
| `pgChart_admissible_clock` | FEQ1's `MBg` structure on the chart with the PG clock `Tc = x 0`, reused from `BHW1.wide_background` |
| `pg_clock_timelike` | the clock's gradient is timelike at every chart point |

### The hole's geometry and the derived integrated gravitational first variation (T2, T3)

| theorem | statement |
|---|---|
| `pg_background` | the hole's inverse metric is an HIL1 `Background` on `D6 (pgRadii M Lam)` (smooth, symmetric, `det < 0`) |
| `EinG_pg` | HIL1's `EinG` equals A5's closed-form `Ein` there |
| **`gravity_first_variation_pg`** | for every smooth symmetric variation of the inverse metric compactly supported inside the chart: `HasDerivAt (HIL1.dS Lam K (giS s M Lam) δ.G) (int sqrt(-g)(G_mn + Lam g_mn) dG^mn/(4K)) 0`. Scope hypothesis: `HIL1.Variation (pgChart M Lam) δ.G Kc` (smooth, symmetric, `Kc` compact inside the chart, support in `Kc`). `s`, `M`, `Lam` arbitrary. |
| **`hilbertIntegrated_pg_derived`** | `HilbertIntegratedPG s M Lam K (fun δ => deriv (fun eps => dS Lam K giS δ.G eps) 0)`: the A7-shaped statement with the first variation DEFINED, not supplied |

### A7's supplied hypothesis closed, and the trap recorded (T4)

| theorem | statement |
|---|---|
| `hilbertIntegrated_A7_closed` | A7's `BHS1.A7.HilbertIntegrated s M Lam K dSgrav` holds for that derived `dSgrav` (A7's analytic `VarOK` is a subclass: level weakened `⊤ → ∞`, static chart inside the enlarged one) |
| `analytic_class_zero` | every field of an A7 `VarOK` variation vanishes identically (HIL1 `varOK_trivial`) |

### Stationarity of the gravity part (T5) and the pointwise premise (T6)

| theorem | statement |
|---|---|
| `gravity_first_variation_zero_pg` | with `s^2 = 1` the gravity first variation is `0` on the enlarged chart |
| `sds_action_EL_pg_discharged` | PGHorizon's pointwise action equations with the pointwise Hilbert premise instantiated by `Sg * Ein / (4K)` and discharged by `rfl` |

### A7's compact-support flux integration and the matter first variation on the enlarged chart (T7, T9)

| theorem | statement |
|---|---|
| `Jfl_contDiffOn_pg`, `Jfl_supp_pg`, `Jfl_ev_zero_pg`, `Jfl_diff_pg`, `pdJ_supp_pg`, `pdJ_cont_pg`, `J_cont_pg`, `J_line_pg` | the A7 flux `J_b = -gam F'(0) sqrt(-g) g^{bc} dP_c` is `C^1` on the chart, has support in `Kc`, and its line derivative exists |
| **`div_integral_zero_pg`** | `int d_b J_b = 0` on the enlarged chart for every `VarPG` variation (compact support inside the chart; no boundary term at `f = 0`) |
| `dline_sgcf_pg`, `sg_cong_pg` | the chart functions `sgcf` and `sqrt(-g) g^{bc}` are differentiable and equal on the enlarged chart |
| **`chart_identity_pg`** | A7's pointwise identity `Dfv = sum EL . delta-phi + sum d_b J^b` on the enlarged chart (the matter Euler-Lagrange operators vanish there: PGHorizon's `matter_action_EL_pg`) |
| `Dfv_off_pg` | the first-variation integrand vanishes off the support |
| **`matter_first_variation_zero_pg`** | `int Dfv = 0` on the enlarged chart for every smooth compactly supported variation of all fields |
| **`total_first_variation_pg`** | gravity's derived first variation plus the matter first variation is `0` on the enlarged chart at the stealth hole |

### Differentiation under the integral and BHW1 stationarity on the enlarged chart (T9, reuse)

| theorem | statement |
|---|---|
| **`matter_hasDeriv_pg`** | FEQ1's `matter_variation` at the wide chart: `HasDerivAt (fun eps => FEQ1.dSm mu gam K W F giS Tc lam0 δ eps) (int FEQ1.DmVal ...) 0` for every smooth compactly supported variation; differentiation under the integral proved (FEQ1's dominated-differentiation and dropped-divergence blocks) |
| `total_stationary_pg` | BHW1's `wide_total_stationary` in this lane's vocabulary: the total action of (A) is stationary at the hole on the enlarged chart |

### The bifurcation exclusion (T8)

| theorem | statement |
|---|---|
| `pg_clock_no_limit_at_bifurcation`, `no_pg_clock_limit_at_bifurcation` | the `s = +1` PG clock has no finite limit at the bifurcation sphere (`r → 2M+` along `t = 0`, `Lam = 0`, `M > 0`) — A10's `no_limit_Tp` |
| `pg_clock_minus_no_limit_at_bifurcation` | the same for the `s = -1` clock — A10's `no_limit_Tm` |
| `pg_clock_tendsto_atBot` | the `s = +1` clock runs to `-infinity` along the slice |
| `pg_clock_no_continuous_extension` | no continuous extension of either PG clock to the bifurcation sphere exists |
| `bifurcation_excluded_from_pg_scope` | the three facts together: the bifurcation sphere is not part of the chart and every PG-chart statement here is a black-hole-branch statement |
| `BlackHoleBranchOnly`, `blackHoleBranchOnly_holds` | the scope predicate every statement carries |

## Words, target by target

- T1 atlas/axis/clock: **PROVED** (atlas and exclusions, scope `D6 (pgRadii M Lam)`; clock reused from BHW1).
- T2 chart background: **PROVED** (chart background).
- T3 integrated gravitational first variation: **PROVED** (integrated first variation derived, enlarged chart,
  smooth compactly supported symmetric inverse-metric variations).
- T4 A7 hypothesis closed: **PROVED** (hypothesis closed) and **PROVED** (vacuity of A7's analytic class).
- T5 gravity first variation zero: **PROVED** (stationary gravity part, `s^2 = 1`, scope).
- T6 pointwise premise discharged: **PROVED** (pointwise premise discharged, scope).
- T7 flux integration: **PROVED** (flux integration extended).
- T9 matter first variation and chart identity: **PROVED** (matter first variation, enlarged chart).
  T9's interchange in A7's own `Phi` vocabulary: **OPEN** (named step below); the same interchange is
  **PROVED** in FEQ1's vocabulary at this chart (`matter_hasDeriv_pg`).
- T8 bifurcation exclusion: **PROVED** (exclusion, `Lam = 0`, `M > 0`).

## First kill

None fired. No numeric threshold is used; no twin compiled; no control failed.

## Exact numbers (each with its source)

All numbers below are produced by `build_s18.py`; the captured files are `qw4_s18_build.out`,
`qw4_s18_axioms.out`, `qw4_s18_twins.out`, `qw4_s18_anchors.out`.

- Record modules compiled from source in the import closure: 66; lane modules: 2;
  errors 0; `sorry` warnings 0 (Lean 4.34.0-rc2, commit 6a10ac8c22be, Mathlib 85e3a25e006c).
- Axiom audit over namespace `QW4S18`: 61 theorems, 0 non-standard (every line `[propext, Classical.choice, Quot.sound]`, no `sorryAx`).
- Twins failing as required: 2/2; controls compiling: 2/2.
- Anchors: 66 record sources unchanged before = after (SHA-256).
- Peak resident memory of one Lean process: 6.52 GB; total Lean wall time 366 s over 68 modules (largest single module 27 s); the run ends `QW4_S18_INTEGRATED BUILD OK`.

## Hypothesis sets (printed in full)

The two headline statements and their hypotheses:

```
gravity_first_variation_pg {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}
    (hV : HIL1.Variation (pgChart M Lam) δ.G Kc) (K : ℝ) :
    HasDerivAt (HIL1.dS Lam K (HIL1.giS s M Lam) δ.G)
      (∫ x, ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) * δ.G m n x) 0
```
with `pgChart M Lam = D6 (pgRadii M Lam)`, `pgRadii M Lam = {r | 0 < r ∧ 0 < wS M Lam r}`, and
`HIL1.Variation U dG Kc` = smooth (`ContDiff ℝ ∞`), symmetric, `Kc` compact inside `U`, all supports in `Kc`.
The value integral is exactly HIL1's `dS` derivative after rewriting `EinG` to A5's `Ein` on the chart; the
(4.61) flux `sqrt(-g)(G^{bc} dΓ^a_bc - G^{ab} dΓ^c_cb)/(4K)` is dropped because it has compact support and is
`C^1` (HIL1's `div_integral_zero'` inside `hilbert_variation`).

```
matter_first_variation_zero_pg (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc) :
    ∫ x, Dfv mu gam K' W F (vS s M Lam) δ x = 0
```
with `VarPG` = smooth (`∞`) fields, `Kc` compact inside the chart, all supports in `Kc`; the
`W(0) = F(0) = 0` hypotheses are A7's own.

## What is OPEN, named

1. **The A7-`Phi` interchange on the enlarged chart.** A7's block (d) (`action_hasDeriv`,
   `stealth_action_stationary`) bounds `|Phi(eps,x)| ≤ C|eps|` on a compact window, proves `Phi` continuous and
   differentiates the integral. That port to `D6 (pgRadii)` is not done here: `Phi_cont` needs
   `cont_Ldens` on the PG chart and `lip_bound` needs the carriers' uniform bounds there. The same interchange
   IS proved at this chart in FEQ1's vocabulary (`matter_hasDeriv_pg`); the missing step is the formal bridge
   `A7.Phi = FEQ1.vj`-density (derivative-of-sum algebra for the varied jet). Named step:
   `A7.Phi` ↔ `FEQ1.vj` density equality on the chart + A7's `Phi_cont`/`lip_bound` port.
2. **The white-hole / bifurcation branch.** A10 forbids it in this chart (no finite limit of the PG clock at the
   bifurcation sphere); an atlas chart covering it would need Kruskal-type coordinates. Not attempted; excluded
   explicitly by `bifurcation_excluded_from_pg_scope`.
3. **The de Sitter horizon radius** (`w = 0`) is excluded, not charted: `degenerate_radius_not_in_pgChart`. A
   second PG chart beyond it is not constructed.

## Reading of the result

- The S18 residual in `SPINE4_lean_foundations/README.md` ("extend A7's compact-support flux integration and
  differentiation under the integral to the enlarged chart; derive the integrated gravitational first variation
  in Lean") is answered on the enlarged chart: the first variation is derived from HIL1's action difference, the
  flux integration is proved there, and the matter first variation vanishes there.
- The pointwise premise of PGHorizon's `sds_action_EL_pg` is instantiated, not assumed.
- A7's `HilbertIntegrated` is true at A7's own chart for the derived first variation, and the reason it said
  nothing (its analytic class is the zero variation) is a compiled theorem here as well.
- Nothing here changes a gate word, adopts anything, or claims closure of row S18 beyond the statements above.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
