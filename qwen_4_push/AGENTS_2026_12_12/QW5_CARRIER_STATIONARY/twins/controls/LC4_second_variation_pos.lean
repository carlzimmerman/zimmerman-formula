import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/- QW5_CARRIER_STATIONARY Lean control LC4: LT4 with the mutation undone — the main file's
   `second_variation_pos`.  Must COMPILE.
   qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
set_option autoImplicit false

theorem second_variation_pos {kp k Wpp eta : ℝ} (he : eta ≠ 0) (hk : k ≠ 0) (hW : 0 < Wpp) :
    0 < kp ^ 2 / eta ^ 2 + Wpp * k ^ 2 := by
  have h1 : 0 ≤ kp ^ 2 / eta ^ 2 := by positivity
  have h2 : 0 < Wpp * k ^ 2 := by
    have : 0 < k ^ 2 := by positivity
    exact mul_pos hW this
  linarith
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
