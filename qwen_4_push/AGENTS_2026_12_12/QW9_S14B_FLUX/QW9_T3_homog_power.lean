import QW9Flux_Sphere

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal
namespace QW9.S14bFlux
open QW5.S14bT

/-- TWIN T3 (must fail): F3 (radial form) with `r` in place of `r⁻¹`. -/
theorem t3_homog_wrong_power {U : X → ℝ} {r : ℝ} (hr : 0 < r) {θ : X} (hθ : ‖θ‖ = 1)
    (hU : DifferentiableAt ℝ U θ) (j : Fin 3) :
    fderiv ℝ (homogExt U) (r • θ) (EuclideanSpace.single j 1)
      = r * (fderiv ℝ U θ (EuclideanSpace.single j 1) - θ j * fderiv ℝ U θ θ) := by
  simpa using fderiv_homog_smul hr hθ hU j

end QW9.S14bFlux
