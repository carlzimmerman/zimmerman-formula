import QW9Flux_Sphere

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal
namespace QW9.S14bFlux
open QW5.S14bT

/-- CONTROL C4 (must compile): the polar decomposition unmutated. -/
theorem c4_polar {a bb : ℝ} (ha : 0 < a) (hab : a < bb) {F : X → ℝ}
    (hFc : Continuous F) (hsupp : Function.support F ⊆ closedShellQ a bb)
    (hcomp : tsupport F ⊆ closedBall (0 : X) bb) :
    ∫ x, F x = ∫ θ : sphere (0 : X) 1, (∫ r in a..bb, r ^ 2 * F (r • (θ : X))) ∂sphereMeas :=
  integral_eq_polar_closed ha hab hFc hsupp hcomp

end QW9.S14bFlux
