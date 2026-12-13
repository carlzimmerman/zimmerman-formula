import QW4EC_Form

/-! Control for TW1 (must COMPILE): T3 (ii) as frozen — C^2 only OFF the centre. -/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

theorem control_TW1_contDiffAt_offcentre (i j : Fin 3) :
    ContDiffAt ℝ 2 (galG 1 1 1 i j) (Pi.single 0 (1 : ℝ) : Fin 3 → ℝ) := by
  refine galG_contDiffAt one_pos (by norm_num) one_pos i j ?_
  unfold sq3
  rw [Finset.sum_eq_single 0]
  · simp
  · intro k _ hk; simp [Pi.single_apply, hk]
  · simp

end QW4EC
