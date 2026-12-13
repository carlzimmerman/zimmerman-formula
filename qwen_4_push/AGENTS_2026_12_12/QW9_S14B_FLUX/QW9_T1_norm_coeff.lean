import QW9Flux_Sphere

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal
namespace QW9.S14bFlux
open QW5.S14bT

/-- TWIN T1 (must fail): F1 with `‖x‖` in place of `‖x‖⁻¹` (a wrong derivative). -/
theorem t1_norm_wrong_coeff {x : X} (hx : x ≠ 0) :
    HasFDerivAt (fun y : X => ‖y‖) ((‖x‖) • innerSL ℝ x) x := by
  simpa using hasFDerivAt_norm hx

end QW9.S14bFlux
