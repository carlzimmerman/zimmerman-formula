import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/- QW5_CARRIER_STATIONARY Lean twin LT4: the main file's `second_variation_pos` with the conclusion
   mutated to `< 0`.  A sum of a nonnegative and a strictly positive term cannot be negative, so this
   must NOT compile.
   qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
set_option autoImplicit false

theorem second_variation_neg {kp k Wpp eta : ℝ} (he : eta ≠ 0) (hk : k ≠ 0) (hW : 0 < Wpp) :
    kp ^ 2 / eta ^ 2 + Wpp * k ^ 2 < 0 := by
  have h1 : 0 ≤ kp ^ 2 / eta ^ 2 := by positivity
  have h2 : 0 < Wpp * k ^ 2 := by
    have : 0 < k ^ 2 := by positivity
    exact mul_pos hW this
  linarith
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
