import SOB1

open Real Filter Topology ContinuousLinearMap

namespace SOB1.Torus

theorem k_gap_twin {l : ℝ} (hl : 0 < l) (m : Fin 3 → ℤ) : (2 * π / l) ^ 2 ≤ lamT l m := by
  unfold lamT
  have := msq_ge_one m
  have h : 0 < (2 * π / l) ^ 2 := by positivity
  nlinarith

end SOB1.Torus
