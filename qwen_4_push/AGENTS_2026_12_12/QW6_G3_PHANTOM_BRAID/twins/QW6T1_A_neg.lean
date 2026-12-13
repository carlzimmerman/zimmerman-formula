/- Twin T1: asserts a ghost (A <= 0) background is healthy. FALSE; fails to compile. -/
import Mathlib
namespace QWBT1
def healthy (A cs2 : ℝ) : Prop := 0 < A ∧ 0 < cs2 ∧ cs2 ≤ 1
-- the twin's claim: A = -1, cs2 = 1/2 is healthy
theorem twin_A_neg : healthy (-1) (1/2) := by
  unfold healthy
  norm_num
end QWBT1

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
