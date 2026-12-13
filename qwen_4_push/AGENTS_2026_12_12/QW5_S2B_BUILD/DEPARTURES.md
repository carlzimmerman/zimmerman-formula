# QW5_S2B_BUILD — DEPARTURES (D1…D8)

Lane QW5_S2B_BUILD (row S2b, qwen_4_push wave 2026-12-12). `FROZEN_CRITERIA.md` was committed
alone first as `653d34e664` and was NOT edited. The entries below are the points where the
literal frozen text and what the Lean evidence supports diverge, or where the lane had to
choose a formalization.

- **D1 — F4b: the frozen factored coercivity form is not what the integral gives.** The frozen
  text reads `Q u >= (K.c / K.a0^2) * (||grad u||^2 / 2 - 2 * (b - a))`. The record's pointwise
  bound `SOB1.Coef.Pf_ge` is
  `K.c/K.a0^2 * ||w||^2/2 - 2*K.c <= P w`; integrating it over `Omega` gives the **unfactored**
  form `(K.c/K.a0^2) * ||grad u||^2 / 2 - 2*K.c*(b-a) <= Q u`, which is what
  `QW5.S2bBuild.Qfun_coercive` proves. The frozen factored form equals the unfactored one plus
  `2c(b-a)(1 - 1/a0^2)`; the two agree exactly iff `a0 = 1`, and the frozen form is the stronger
  statement for `a0 > 1` and the weaker for `a0 < 1`. The lane does not claim the factored form
  and does not refute it; it is left OPEN as a distinct statement. Exact arithmetic witness:
  `qw5s2b_math.py`, block A5, `c=1, a0=2, b-a=1, ||grad||^2=4` -> difference `3/2`; block A5b
  shows the two forms coincide at `a0 = 1`.
- **D2 — smoothness index in `SmoothCC`.** `ContDiff` carries the scoped notation `∞` for
  `(⊤ : ℕ∞) : ℕ∞ω` (smooth) and `⊤`/`ω` for `⊤ : ℕ∞ω` (analytic). The frozen text says
  `ContDiff ℝ top`; `QW5S2B_Space.SmoothCC` uses `ContDiff ℝ ∞` (smooth), which is exactly what
  `ContDiffBump.contDiff` provides and what the witness `bumpCC` inhabits. Nothing in the lane
  needs analyticity; every use is `differentiable` and `continuous_deriv`.
- **D3 — the completion is of the graph space, proved equal to the graph image.**
  `GraphSpace a b := Submodule.span ℝ (range graphFun)`. The graph image is itself a submodule
  (`ccSubmodule`, from pointwise additivity of `graphFun`), so `graphSpace_eq` proves
  `GraphSpace = ccSubmodule`: the span *is* the image of `C_c^inf((a,b))` under the graph map.
  The completion `H a b = UniformSpace.Completion (GraphSpace a b)` is therefore literally the
  completion of `C_c^inf(Omega)` under the graph norm, not of a larger abstract span.
- **D4 — F4c/F4d/F4e/F5/F6 reported OPEN with named definitions.** The frozen words allow
  `OPEN (step)` and the lane's word is `REDUCED`. The statements are frozen as `def ... : Prop`
  in `QW5S2B_Floor.lean` (`MidpointGap`, `StrictConvexQ`, `WLSC`, `PoincareTest`/`PoincareCC`,
  `ExistsUniqueMin`) so the next wave has the exact goals. What blocked the midpoint gap was the
  bookkeeping of the a.e. coefficient equalities of `grad` on the completion
  (`Lp.coeFn_sub`/`coeFn_add`/`coeFn_smul` at the two midpoints); the record's pointwise
  `Spine4.S2b.formB_midpoint_gap` is compiled from source here and is available.
- **D5 — F7 (ball/cube) NOT BUILT.** Only the 1-D interval is instantiated. No 1-D claim is
  transferred to `R^n`; the multi-dimensional coordinate-box/Fubini step remains the O2 item of
  QW4_S2B_WEAK.
- **D6 — the ambient measure is `volume.restrict (Set.Ioo a b)`.** The frozen definition says
  `integral_Omega`; `μΩ a b := volume.restrict (Set.Ioo a b)` is that integral, so the graph
  norm, the energy and the weak-derivative integrals are all over `Omega` and no support lemma
  off `Omega` is needed.
- **D7 — the peak child RSS reading 3129.5 MiB coincides with the QW4_S2B_WEAK figure.** Both
  runs peak while loading Mathlib's oleans, which is the same work in every Lean process; the
  number is reported as measured by `resource.getrusage(RUSAGE_CHILDREN)` and is not a property
  of the lane's modules.
- **D8 — the axiom audit walks the prefix `QW5`.** The audit command of the build script takes a
  single-component identifier; the lane namespace is `QW5.S2bBuild`, so the audit is run over
  `QW5` and every line printed is a lane declaration. 80 theorems, non-standard 0.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
