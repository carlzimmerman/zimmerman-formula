import SOB1

open MeasureTheory Real Set Filter Topology

namespace SOB1.EX

open SOB1.R3 (E3)

theorem absorb_twin {M C D : ℝ} (hM : 0 ≤ M) (hD : 0 ≤ D) (h : M ≤ C + D * Real.sqrt M) : M ≤ 2 * C + D ^ 2 := by
  nlinarith [sq_nonneg (D - Real.sqrt M), Real.sq_sqrt hM, Real.sqrt_nonneg M]

end SOB1.EX
