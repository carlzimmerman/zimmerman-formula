import QWMD_Poincare1

/-!
# QW5_S2B_MULTID — the volume class of the floor: bounded domains carry a finite measure

The coercivity offset of `Qfun_coercive` is `2 c vol(Omega)`, so the direct method needs
`IsFiniteMeasure (muOmega Omega)`. This module discharges that hypothesis for **every** `Omega`
contained in a compact set — in particular for `Metric.ball c r` and for the cube
`{x | forall i, 0 < x i < L}`, both of which lie in a closed ball. Nothing here is dimension
specific: `E` is any finite-dimensional real inner product space, so `d = 1, 2, 3` and every
`Omega` of the ball/cube shape are covered at once.

The record's interval `Ioo a b` is already handled by `isFiniteMeasure_μΩ_interval`
(`QWMD_Poincare1`), independently of this module.
-/

noncomputable section

open MeasureTheory
open scoped ContDiff ENNReal InnerProductSpace RealInnerProductSpace

namespace QW5.S2bMulti

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

variable {Ω : Set E}

/-- **A measurable domain inside a compact set carries a finite measure.** -/
theorem isFiniteMeasure_restrict_of_subset_compact {K : Set E} (hK : IsCompact K)
    (hΩm : MeasurableSet Ω) (hΩ : Ω ⊆ K) : IsFiniteMeasure (μΩ Ω) := by
  constructor
  rw [Measure.restrict_apply_univ]
  exact lt_of_le_of_lt (measure_mono hΩ) hK.measure_lt_top

/-- **A measurable domain inside a closed ball carries a finite measure.** The ball and the cube
are both of this shape. -/
theorem isFiniteMeasure_of_subset_closedBall {c : E} {R : ℝ} (hR : 0 ≤ R)
    (hΩm : MeasurableSet Ω) (hΩ : Ω ⊆ Metric.closedBall c R) : IsFiniteMeasure (μΩ Ω) :=
  isFiniteMeasure_restrict_of_subset_compact
    (isCompact_closedBall c R) hΩm hΩ

/-- A domain of zero volume carries the zero measure. -/
theorem restrict_eq_zero_of_measure_zero (hΩm : MeasurableSet Ω) (h : volume Ω = 0) :
    μΩ Ω = 0 := by
  ext s hs
  simpa [Measure.restrict_apply hs] using
    measure_mono_null (Set.inter_subset_right (s := s) (t := Ω)) h

end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
