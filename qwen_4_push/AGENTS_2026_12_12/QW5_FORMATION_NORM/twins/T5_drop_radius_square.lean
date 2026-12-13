import Mathlib

namespace QW5NormTwinRadius

/-- TWIN (must FAIL on content): drops the x^2 in p = (Q-C)/x^2. -/
theorem held_p_ratio_bad (T x : ℝ) (hT : 0 ≤ T) (hx : x ≠ 0) :
    (T / (T + x ^ 2)) / (1 - T / (T + x ^ 2)) = T / x := by
  have hx2 : 0 < x ^ 2 := sq_pos_of_ne_zero hx
  have hden : T + x ^ 2 ≠ 0 := by positivity
  field_simp
  ring

end QW5NormTwinRadius

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
