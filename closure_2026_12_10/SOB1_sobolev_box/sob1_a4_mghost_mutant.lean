import SOB1

open Real Filter Topology ContinuousLinearMap

namespace SOB1.Torus

theorem km1_mode_T3_twin {l eps r : ℝ} (hl : 0 < l) (he : eps < 0) (ha : 0 < r * eps) (ha2 : r * eps < 2) (m : Lam)
    (om : ℝ) :
    DRV1.km1M eps (sqrt (lamT l m.1)) om r 2 2
        - DRV1.km1M eps (sqrt (lamT l m.1)) om r 0 2 ^ 2 / DRV1.km1M eps (sqrt (lamT l m.1)) om r 0 0
        - DRV1.km1M eps (sqrt (lamT l m.1)) om r 1 2 ^ 2 / DRV1.km1M eps (sqrt (lamT l m.1)) om r 1 1
      = (8 + 12 * eps) / eps * om ^ 2 - 4 * (2 - r * eps) / (r * eps) * lamT l m.1 ∧
    0 < (8 + 12 * eps) / eps ∧ 0 < 4 * (2 - r * eps) / (r * eps) := by
  have hlam : 0 < lamT l m.1 := lt_of_lt_of_le (by positivity) (k_gap hl m)
  have hk : sqrt (lamT l m.1) ≠ 0 := (sqrt_pos.2 hlam).ne'
  have hr : r ≠ 0 := by rintro rfl; simp at ha
  obtain ⟨hA, hB, -, -⟩ := DRV1.scalar_healthy eps (r * eps) he ha ha2
  refine ⟨?_, hA, hB⟩
  rw [DRV1.reduced_scalar eps _ om r hk he.ne' hr, sq_sqrt hlam.le]

end SOB1.Torus
