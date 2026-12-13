import Mathlib

namespace QW5NormCtrlRadius

/-- CONTROL (must COMPILE): the correct p/(1-p) = T/x^2 with p = T/(T+x^2). -/
theorem held_p_ratio (T x : ℝ) (hT : 0 ≤ T) (hx : x ≠ 0) :
    (T / (T + x ^ 2)) / (1 - T / (T + x ^ 2)) = T / x ^ 2 := by
  have hx2 : 0 < x ^ 2 := sq_pos_of_ne_zero hx
  have hden : T + x ^ 2 ≠ 0 := by positivity
  field_simp
  ring

end QW5NormCtrlRadius

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
