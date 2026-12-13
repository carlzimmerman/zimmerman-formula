/- Twin T2: asserts c_s^2 = 3/2 is inside the frozen band 0 < c_s^2 <= 1. FALSE; fails. -/
import Mathlib
namespace QWBT2
def inband (cs2 : ℝ) : Prop := 0 < cs2 ∧ cs2 ≤ 1
theorem twin_cs2_out : inband (3/2) := by
  unfold inband
  norm_num
end QWBT2

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
