import QW9Flux_Sphere

noncomputable section
open MeasureTheory Metric Set Filter Topology
open scoped ContDiff ENNReal
namespace QW9.S14bFlux
open QW5.S14bT

/-- CONTROL C5 (must compile): the cutoff weight unmutated. -/
theorem c5_weight_pos {bb : ℝ} (hb : 0 < bb) :
    0 < ∫ r in bb / 4..bb, r ^ 2 * (sphereBump hb : ℝ → ℝ) r :=
  sphereBump_weight_pos (hb := hb)

end QW9.S14bFlux
