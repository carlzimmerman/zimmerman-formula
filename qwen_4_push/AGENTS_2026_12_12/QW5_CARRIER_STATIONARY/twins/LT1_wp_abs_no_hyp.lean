import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith

/- QW5_CARRIER_STATIONARY Lean twin LT1: the main file's `wp_abs` with its `|p| < 1` hypothesis dropped.
   The absolute value of the denominator cannot be opened without that hypothesis, so this must NOT compile.
   qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
set_option autoImplicit false

theorem wp_abs_no_hyp (p : ℝ) : |p / (1 - |p|)| = |p| / (1 - |p|) := by
  rw [abs_div, abs_of_pos (by linarith : 0 < 1 - |p|)]
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
