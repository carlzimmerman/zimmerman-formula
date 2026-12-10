import ELV1.Nulls3

open Set Filter Topology MeasureTheory Finset

namespace ELV1.D3
open DRV1

variable {n : ℕ}

theorem Jv_hasFDerivAt_zero_mutant {a0 : ℝ} (ha : 0 < a0) :
    HasFDerivAt (fun v : Eu n => v) (0 : Eu n →L[ℝ] Eu n) 0 := by
  rw [hasFDerivAt_iff_isLittleO_nhds_zero]
  simp only [zero_add, zero_apply, sub_zero, Jv_zero]
  rw [Asymptotics.isLittleO_iff]
  intro c hc
  filter_upwards [Metric.ball_mem_nhds (0 : Eu n) (mul_pos hc ha)] with h hh
  rw [mem_ball_zero_iff] at hh
  have h0 := norm_nonneg h
  calc ‖Jv a0 h‖ ≤ ‖h‖ ^ 2 / a0 := Jv_norm_le ha h
    _ ≤ c * ‖h‖ := by
      rw [div_le_iff₀ ha]
      nlinarith [mul_le_mul_of_nonneg_left hh.le h0]

end ELV1.D3
