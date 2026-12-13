import QW9Flux_Sphere

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal
namespace QW9.S14bFlux
open QW5.S14bT

/-- CONTROL C1 (must compile): F1 unmutated. -/
theorem c1_norm_coeff {x : X} (hx : x ≠ 0) :
    HasFDerivAt (fun y : X => ‖y‖) ((‖x‖)⁻¹ • innerSL ℝ x) x :=
  hasFDerivAt_norm hx

end QW9.S14bFlux
