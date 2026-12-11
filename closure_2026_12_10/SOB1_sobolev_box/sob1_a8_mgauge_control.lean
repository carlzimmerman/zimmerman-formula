import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.EX

open SOB1.R3 (E3)

theorem gauge_invariance_twin {α : Type*} [MeasurableSpace α] {μ : Measure α} {s u : α → ℝ}
    (hs : Integrable s μ) (hsu : Integrable (fun x => s x * u x) μ) (h0 : ∫ x, s x ∂μ = 0) (c : ℝ) :
    ∫ x, s x * (u x - c) ∂μ = ∫ x, s x * u x ∂μ := by
  have e : (fun x => s x * (u x - c)) = fun x => s x * u x - s x * c := by funext x; ring
  rw [e, integral_sub hsu (hs.mul_const c), integral_mul_const, h0, zero_mul, sub_zero]

end SOB1.EX
