import QWMD_Wseq
import QWMD_Shapes

/-!
# QW5_S2B_MULTID — `ExistsUniqueMin` closed for `d = 1`, and the dimension-agnostic assembly

`existsUniqueMin_of_poincare` is the dimension-agnostic assembly: for **any** finite-dimensional
real inner product space `E`, **any** measurable `Omega` of finite volume, and **any** Poincare
constant `C` for which `PoincareTest C Omega` holds, the direct method closes `ExistsUniqueMin`,
using `WeakSeqCompact` (proved unconditionally in `QWMD_Wseq` for every `Omega`).

At `d = 1` (`E = R`, `Omega = Ioo a b`) the Poincare input is proved
(`poincareTest_interval`, record constant `(b-a)^2`), so the whole S2b chain closes there:
`GradInj`, `StrictConvexQ`, `ExistsUniqueMin`, unconditionally in `K`, `a`, `b` and `ell`.

At `d >= 2` the same theorem reduces the floor to the single named statement
`PoincareTest C Omega`; `isFiniteMeasure_of_subset_closedBall` supplies the volume hypothesis for
the ball and the cube. Nothing else is missing: that is the exact residual of the multi-D floor.
-/

noncomputable section

open MeasureTheory Filter Topology
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E} {C : ℝ}

/-- **The dimension-agnostic assembly**: `PoincareTest C Omega` + `vol(Omega) < infinity` give
`ExistsUniqueMin`, in every dimension and for every domain. No other input is missing. -/
theorem existsUniqueMin_of_poincare (K : SOB1.Coef) (hC : PoincareTest C Ω) (hC0 : 0 ≤ C)
    (hΩ : IsFiniteMeasure (μΩ Ω)) (ell : H Ω →L[ℝ] ℝ) : ExistsUniqueMin K Ω ell :=
  existsUniqueMin_of_weakSeqCompact K hC hC0 hΩ ell (weakSeqCompact Ω)

/-- The same for a domain inside a closed ball (the ball, the cube), where the volume hypothesis
is discharged instead of assumed. -/
theorem existsUniqueMin_of_poincare_of_subset_closedBall (K : SOB1.Coef) (hC : PoincareTest C Ω)
    (hC0 : 0 ≤ C) {c : E} {R : ℝ} (hR : 0 ≤ R) (hΩm : MeasurableSet Ω)
    (hΩ : Ω ⊆ Metric.closedBall c R) (ell : H Ω →L[ℝ] ℝ) : ExistsUniqueMin K Ω ell :=
  existsUniqueMin_of_poincare K hC hC0 (isFiniteMeasure_of_subset_closedBall hR hΩm hΩ) ell

/-! ## `d = 1`: the interval class, closed outright -/

/-- **`GradInj` for `d = 1`**, from the interval Poincare inequality. -/
theorem gradInj_interval (a b : ℝ) : GradInj (E := ℝ) (Set.Ioo a b) :=
  gradInj_of_poincare (poincareTest_interval a b) (poincareConst_interval_nonneg a b)

/-- **`StrictConvexQ` for `d = 1`**, closed. -/
theorem strictConvexQ_interval (K : SOB1.Coef) (a b : ℝ) :
    StrictConvexQ K (Set.Ioo a b) :=
  strictConvexQ_of_gradInj K (gradInj_interval a b)

/-- **`ExistsUniqueMin` for `d = 1`, CLOSED (unconditional)** — every record coefficient, every
interval, every continuous linear functional. -/
theorem existsUniqueMin_interval (K : SOB1.Coef) (a b : ℝ) (ell : H (Set.Ioo a b) →L[ℝ] ℝ) :
    ExistsUniqueMin K (Set.Ioo a b) ell :=
  existsUniqueMin_of_poincare K (poincareTest_interval a b) (poincareConst_interval_nonneg a b)
    (isFiniteMeasure_μΩ_interval a b) ell

/-- A concrete coefficient, so the hypothesis set of `existsUniqueMin_interval` is inhabited by an
explicitly written term (`c = 1`, `a0 = 1`). -/
def coefOne : SOB1.Coef := ⟨1, 1, one_pos, one_pos⟩

/-- **Witness for the whole chain at `d = 1`**: on `(0,1)`, with the record coefficient
`c = a0 = 1` and the zero functional, `Qfun - ell` has a unique minimiser. -/
theorem existsUniqueMin_witness_interval :
    ∃! x : H (Set.Ioo (0 : ℝ) 1), ∀ y : H (Set.Ioo (0 : ℝ) 1),
      Qfun coefOne x - (0 : H (Set.Ioo (0 : ℝ) 1) →L[ℝ] ℝ) x ≤
        Qfun coefOne y - (0 : H (Set.Ioo (0 : ℝ) 1) →L[ℝ] ℝ) y :=
  existsUniqueMin_interval coefOne 0 1 0

/-- The hypothesis set at the frozen witness `Omega = (0,1)` is inhabited: the admissible space
there is a separable complete inner product space. -/
theorem instances_at_witness_interval :
    Nonempty (InnerProductSpace ℝ (H (Set.Ioo (0 : ℝ) 1))) ∧
      CompleteSpace (H (Set.Ioo (0 : ℝ) 1)) ∧
      TopologicalSpace.SeparableSpace (H (Set.Ioo (0 : ℝ) 1)) :=
  ⟨innerProductSpace_H _, completeSpace_H _, separableSpace_H _⟩

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
