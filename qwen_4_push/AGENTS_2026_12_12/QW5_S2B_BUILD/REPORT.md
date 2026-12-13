# QW5_S2B_BUILD — REPORT (row S2b: the weak space, built)

Lane QW5_S2B_BUILD, qwen_4_push wave 2026-12-12. Information only: this lane adopts nothing,
writes no gate word, and edits no record file. kappa = 1/2, the share 5.41 and L* stay FITTED.
Footings (canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2) are never pooled; this
lane is pure mathematics on the static AQUAL sector and prints no footing number at all.

Criteria: `FROZEN_CRITERIA.md`, committed ALONE first as `653d34e664`, not edited.
Build: `build_qw5s2b.py`; captures `qw5_s2b_build.out`, `qw5_s2b_axioms.out`,
`qw5_s2b_twins.out`, `qw5_s2b_anchors.out`; exact witnesses `qw5s2b_math.py` ->
`qw5_s2b_math.out`.

## 1. Verdict — lane word

**REDUCED (completion built, floor list sharpened to the named analytic steps).**

The completion exists in Lean: `H a b := UniformSpace.Completion (GraphSpace a b)` is a
complete normed space over R carrying the graph norm
`||u||^2 = integral_Omega (|u'|^2 + u^2)` exactly, with the dense embedding, the linear and
uniform universal properties, the graph-norm decomposition `||x||^2 = ||incl x||^2 + ||grad x||^2`,
and the weak derivative of every element proved. The record's exact density
`|grad u|^3/(a0+|grad u|)` is proved to be a genuine energy density on that space with its
upper bound and its coercivity. What is not proved — and is now five exact Lean statements
instead of the O1–O9 list of word problems — is the midpoint gap on the completion, strict
convexity, weak lower semicontinuity, the interval Poincare assembly, and the minimiser
existence/uniqueness theorem.

No frozen claim was refuted. One frozen statement is *not what the evidence supports* and is
recorded in `DEPARTURES.md` D1: the frozen F4b factored the coercivity constant through
`(c/a0^2)`; the integral of the record's own pointwise bound gives the unfactored form, and the
two differ by `2c(b-a)(1 - 1/a0^2)`, which is not zero unless `a0 = 1`. The proved statement is
the unfactored one; the factored one is not claimed.

## 2. Per-claim words

| item | word | Lean name(s) |
|---|---|---|
| F1 completion, isometry, graph norm | **PROVED** (scope: 1-D interval `(a,b)`) | `emb_norm`, `norm_sq_decomp`, `norm_graphFun`, `denseRange_toH`, `graphSpace_eq` |
| F2 dense embedding + universal property | **PROVED** (scope: the F1 space) | `dense_range_graphFun`, `universal_property_linear`, `universal_property_uniform` |
| F3 weak derivative of every element | **PROVED** | `has_weak_deriv`, `ibp_test`, `ibp_test_volume`, `lp_norm_sq`, `wL_emb_eq_zero` |
| F4a energy well defined | **PROVED** | `integrable_Pf_grad`, `Qfun_nonneg`, `Qfun_le`, `Qfun_eq_zero` |
| F4b coercivity | **PROVED** (unfactored form; the frozen factored form is D1, not claimed) | `Qfun_coercive` |
| F4c midpoint gap (exact density) | **OPEN** (named step) | `MidpointGap` in `QW5S2B_Floor.lean`; the record's pointwise `Spine4.S2b.formB_midpoint_gap` is compiled and available |
| F4d strict convexity | **OPEN** (needs F4c and the gradient injectivity that F5 supplies) | `StrictConvexQ` |
| F4e weak lower semicontinuity | **OPEN** (named step) | `WLSC` |
| F5 Poincare–Wirtinger, 1-D | **OPEN at test level; pointwise engine PROVED** | engine `abs_le_integral_deriv` (PROVED: `|u x| <= integral_Omega |u'|`); assembly named `PoincareCC` / `PoincareTest` |
| F6 existence + uniqueness | **OPEN** (named step, conditional on F4c/F5/F4e) | `ExistsUniqueMin` |
| F7 ball/cube extension | **NOT BUILT** — the 1-D construction is what the modules instantiate | — |

Row S2b stays OPEN. This lane changes no gate word and claims closure only for the rows above.

## 3. What the Lean build certifies

Build from source, one Lean process at a time, into an empty folder outside the repository; the
record's own lake build folder is off `LEAN_PATH`; `LEAN_NUM_THREADS=2`; `nice -n 10`.

- toolchain Lean 4.34.0-rc2 (commit `6a10ac8c22beadecabdbb0919c2b50214762f91d`); Mathlib
  `85e3a25e006c35636f0e53b0e9296caca2685bc0` (`lake-manifest.json`).
- record modules compiled from source: `ELV1.Variation3`, `DRV1.Law`, `ELV1.FormB3`,
  `DRV1.Lattice`, `SOB1.Pointwise`, `S2b.FormB` — all exit 0, zero sorry warnings.
- lane modules compiled from source: `QW5S2B_Phi`, `QW5S2B_Space`, `QW5S2B_Poincare`,
  `QW5S2B_Energy`, `QW5S2B_Floor`, `QW5S2B_Witness` — all exit 0, zero sorry warnings.
- axiom audit: **80 theorems under the lane namespace, non-standard 0**; every line is exactly
  `[propext, Classical.choice, Quot.sound]` (`qw5_s2b_axioms.out`).
- source scan: 0 lines with `sorry / admit / axiom / native_decide / unsafe / implemented_by`.
- twins: **5/5 fail as required**; controls: **5/5 compile** (`qw5_s2b_twins.out`).
- anchors: 6 record sources in the import closure, SHA-256 identical before and after
  (`qw5_s2b_anchors.out`).
- peak child resident memory: **3129.5 MiB** (`qw5_s2b_build.out`; a repeat run of the
  same recipe read 3127.8 MiB, so the figure is run-to-run stable to about 2 MiB and is
  dominated by loading Mathlib's oleans, not by the lane's modules).
- wall time: 71 s. Run ends `QW5_S2B_BUILD BUILD OK`.

Witnesses (`QW5S2B_Witness.lean`): a genuine non-zero test function `bumpCC` (a `ContDiffBump`
of radius `(b-a)/4` at the midpoint, `ContDiff ℝ ∞`, tsupport inside `(a,b)`, value 1 at the
centre so it is not the zero function), the concrete coefficient `witnessCoef = <c=1, a0=1>`,
and `Qfun witnessCoef 0 = 0`. No frozen statement is vacuous on the empty space.

## 4. The proofs, in one line each

- **F1** (`QW5S2B_Space`). `SmoothCC a b = C_c^inf((a,b))` as a subtype (no vector-space
  structure assumed). `graphFun u = (u, u')` in `WithLp 2 (L^2(Omega) x L^2(Omega))`, whose
  norm is `sqrt(int |u'|^2 + int u^2)` by `WithLp.prod_norm_eq_add` at `p = 2`. The graph image
  is a submodule (`ccSubmodule`, from pointwise additivity of `graphFun` via `MemLp.toLp_add`),
  so `GraphSpace = span(range graphFun)` is the image itself. `H = Completion GraphSpace`;
  `emb = (Submodule.subtypeL).fromCompletion` is an isometry by density and closedness
  (`emb_norm`), whence `norm_sq_decomp` and `norm_graphFun`.
- **F2**. Density of the graph image follows from `Completion.denseRange_coe` plus
  `GraphSpace = image`. The universal properties are `ContinuousLinearMap.fromCompletion_unique`
  and `Completion.extension_unique`, transported through the same isometry.
- **F3**. For a test function pair `u, phi`, integration by parts on the line
  (`MeasureTheory.integral_mul_deriv_eq_deriv_mul_of_integrable`) gives
  `int phi * u' = -int phi' * u`. The functional `wL phi = weakFst + weakSnd` is a continuous
  linear functional on the ambient space; it vanishes on the graph image and hence on its span
  (`graphSpace_le_ker`), so on the completion by `Completion.induction_on`
  (`wL_emb_eq_zero`), which is exactly `has_weak_deriv`.
- **F4a**. `K.Pf` is continuous, non-negative, and bounded by `(c/a0^2)||.||^2`
  (the record's `Pf_continuous`, `Pf_nonneg`, `Pf_le`), so the composition with `grad` is
  integrable over the finite measure `Omega`.
- **F4b**. Integrate the record's `Pf_ge`
  (`c/a0^2 * ||w||^2/2 - 2c <= P w`) against `Omega`; the constant term contributes
  `2c(b-a)`, the quadratic term `(c/a0^2)||grad||^2/2`. The frozen factored form multiplies the
  whole bracket by `c/a0^2` and therefore differs by `2c(b-a)(1 - 1/a0^2)` (D1).
- **F5 engine**. For `x` in `Omega`, the fundamental theorem of calculus on `a..x` and
  `u(a) = 0` (the support lies in `Omega`) give `u x = int_{a..x} u'`, so
  `|u x| <= int_{Omega} |u'|` by monotonicity of the set integral
  (`abs_le_integral_deriv`). The remaining assembly (Cauchy–Schwarz and the constant integral)
  is the named step.

## 5. The sharpened floor list (what the next wave picks up)

The O1–O9 list of QW4_S2B_WEAK named missing Mathlib machinery and record facts. The completion
is now built, so what remains is five exact statements in `QW5S2B_Floor.lean`,
each a `def ... : Prop` (a statement without a proof, not an axiom):

1. `MidpointGap K a b` — integrate `Spine4.S2b.formB_midpoint_gap` over `Omega` with the a.e.
   coefficient equalities `grad (x - y) = grad x - grad y` and
   `grad ((x+y)/2) = (grad x + grad y)/2` (`Lp.coeFn_sub`, `Lp.coeFn_add`, `Lp.coeFn_smul`).
2. `StrictConvexQ K a b` — from `MidpointGap`, `phi > 0` off zero, and gradient injectivity.
3. `WLSC K a b` — weak convergence stated by the duality pairing `forall ell, ell (xn n) -> ell x`;
   the intended route is the Bregman subgradient identity `Q x = sup_y (Q y + dQ_y(x-y))` with
   `Spine4.S2b.Pf_subgrad`, which needs no weak-compactness input.
4. `PoincareTest a b` (equivalently `PoincareCC a b`) — the Cauchy–Schwarz assembly on top of
   the proved engine `abs_le_integral_deriv`.
5. `ExistsUniqueMin K a b ell` — the direct method: coercivity (F4b) plus `PoincareTest` for
   the graph norm, `MidpointGap` for the Cauchy estimate (the split bound sharpened to
   `||q||^2 <= C*M + C*M^(2/3)` with `M = int phi(|q|/4)`, which follows from
   `phi_split` and Holder on the two regimes `|q| <= 4a0` / `|q| > 4a0`), completeness for the
   limit, and `WLSC` for minimality.

No missing *Mathlib* API blocks any of the five: each is now a statement about a space that
exists in this lane. The one external fact still consumed is the record's pointwise Bregman
estimate `Spine4.S2b.formB_midpoint_gap`, compiled here from source with standard axioms.

## 6. Numbers, each with its source and hypothesis set

Source `qw5s2b_math.py` -> `qw5_s2b_math.out` (EXACT rational only, stdlib, no network):

| number | value | source line / hypothesis set |
|---|---|---|
| exact checks passed | `420` | `qw5_s2b_math.out`, last line; Fraction arithmetic |
| midpoint identity | exact equality at `4 x 4 x 3` rational samples | A1 block: `a in {1,2,5/2,10}`, `s,t` rationals `>= 0`, `s != t` |
| split inequality | holds at `4 x 40` exact points | A2 block: `min(s^2, s^3/(4a)) <= 32 phi(s/4)`, `a in {1,2,1/4,100}` |
| quadratic control | holds at `4 x 30` exact points | A3 block: `s^2/2 - a^2/2 <= phi(s)` |
| upper bound and non-negativity | holds at `3 x 25` exact points | A4 block: `0 <= phi(s) <= s^2` |
| factored minus unfactored RHS | `3/2` | A5 block: `c=1, a0=2, b-a=1, ||grad||^2=4` |
| forms agree | `0` at `a0 = 1` | A5b block: same data with `a0 = 1` |
| bump radii | `rIn = 1/8`, `rOut = 1/4` (for `b-a = 1`) | A6 block; hypothesis `a < b` |

Source `qw5_s2b_build.out` / `qw5_s2b_axioms.out` / `qw5_s2b_twins.out`: 6 record modules and
6 lane modules from source; 80 theorems, non-standard axioms 0; twins 5/5 fail, controls 5/5
compile; 6 anchors unchanged; peak child RSS 3129.5 MiB; Lean 4.34.0-rc2; Mathlib `85e3a25e...`.

These numbers are mathematical witnesses and build statistics only: no measurement, no fit, no
gate number. Nothing here enters the record without the rerunnable script and build recipe in
this folder.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
