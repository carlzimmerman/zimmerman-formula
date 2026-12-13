import QW9Flux_Sphere

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal
namespace QW9.S14bFlux
open QW5.S14bT

/-- TWIN T4 (must fail): the polar decomposition with `r` in place of `r ^ 2`. -/
theorem t4_polar_wrong_weight {a bb : ℝ} (ha : 0 < a) (hab : a < bb) {F : X → ℝ}
    (hFc : Continuous F) (hsupp : Function.support F ⊆ closedShellQ a bb)
    (hcomp : tsupport F ⊆ closedBall (0 : X) bb) :
    ∫ x, F x = ∫ θ : sphere (0 : X) 1, (∫ r in a..bb, r * F (r • (θ : X))) ∂sphereMeas := by
  simpa using integral_eq_polar_closed ha hab hFc hsupp hcomp

end QW9.S14bFlux
