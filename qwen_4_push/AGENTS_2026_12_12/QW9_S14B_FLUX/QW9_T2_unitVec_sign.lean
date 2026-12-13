import QW9Flux_Sphere

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal
namespace QW9.S14bFlux
open QW5.S14bT

/-- TWIN T2 (must fail): F2's directional formula with `+` in place of `-`. -/
theorem t2_unitVec_wrong_sign {x v : X} (hx : x ≠ 0) :
    fderiv ℝ (fun y : X => (‖y‖)⁻¹ • y) x v
      = (‖x‖)⁻¹ • v + ((-(‖x‖ ^ 2)⁻¹ * ((‖x‖)⁻¹ * innerSL ℝ x v))) • x := by
  simpa using fderiv_unitVec_apply (v := v) hx

end QW9.S14bFlux
