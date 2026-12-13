import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
-- CONTROL for QW5_T2 (mutation undone): the correct sharp bound C(Y) <= (125/64) C(0.8Y).
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
namespace QW5CarrierDynC2
theorem sharp_control {Y r1 r2 : ℝ} (hY : 0 < Y) (hr1 : 0 ≤ r1) (hr2 : 0 ≤ r2)
    (hle : r2 ≤ r1) :
    r1 * ((4 / 5 : ℝ) * Y) ^ 3 / 3 + r2 * (Y ^ 3 - ((4 / 5 : ℝ) * Y) ^ 3) / 3 ≤
      (125 / 64 : ℝ) * (r1 * ((4 / 5 : ℝ) * Y) ^ 3 / 3) := by
  have hY3 : 0 < Y ^ 3 := by positivity
  nlinarith [mul_nonneg hr1 hY3.le, mul_nonneg hr2 hY3.le, sub_nonneg.mpr hle]
end QW5CarrierDynC2
