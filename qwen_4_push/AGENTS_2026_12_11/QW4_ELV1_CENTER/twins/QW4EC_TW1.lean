import QW4EC_Form

/-! TW1 (must FAIL): T3 (ii) mutated to claim C^1 of the medium AT THE CENTRE. False for k > 0: near
    the centre the medium is only O(|x|), so its derivative does not exist there. -/

open Set Filter Topology MeasureTheory Finset

namespace QW4EC

open ELV1.D3

theorem twin_TW1_contDiffAt_centre :
    ContDiffAt ℝ 1 (galG 1 1 1 0 0) 0 :=
  (galG_contDiffAt (a0 := 1) (k := 1) (R0 := 1) one_pos (by norm_num) one_pos 0 0
    (x := 0) (by simp [sq3])).of_le (by norm_num)

end QW4EC
