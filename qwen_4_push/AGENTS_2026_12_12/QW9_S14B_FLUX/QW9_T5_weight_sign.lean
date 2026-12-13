import QW9Flux_Sphere

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal
namespace QW9.S14bFlux
open QW5.S14bT

/-- TWIN T5 (must fail): the cutoff weight with the sign reversed. -/
theorem t5_weight_negative {bb : ℝ} (hb : 0 < bb) :
    (∫ r in bb / 4..bb, r ^ 2 * (sphereBump hb : ℝ → ℝ) r) < 0 := by
  have hpos := sphereBump_weight_pos (b := bb) hb
  linarith

end QW9.S14bFlux
