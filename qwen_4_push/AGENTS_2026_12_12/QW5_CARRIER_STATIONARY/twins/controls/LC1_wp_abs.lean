import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/- QW5_CARRIER_STATIONARY Lean control LC1: LT1 with the mutation undone — the main file's `wp_abs`
   with its `|p| < 1` hypothesis.  Must COMPILE.
   qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
set_option autoImplicit false

theorem wp_abs {p : ℝ} (hp : |p| < 1) : |p / (1 - |p|)| = |p| / (1 - |p|) := by
  have h : 0 < 1 - |p| := by linarith
  rw [abs_div, abs_of_pos h]
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
