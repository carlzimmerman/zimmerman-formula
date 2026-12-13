import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
-- TWIN (must FAIL on content): the sharp two-shell bound at s = 4/5 with the factor s^3
-- in place of 1/s^3.  The lane's theorem is C(Y) <= (125/64) C(0.8Y); s^3 = 64/125 < 1
-- reverses it.  qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
namespace QW5CarrierDynT2
theorem sharp_wrong_factor {Y r1 r2 : ℝ} (hY : 0 < Y) (hr1 : 0 ≤ r1) (hr2 : 0 ≤ r2)
    (hle : r2 ≤ r1) :
    r1 * ((4 / 5 : ℝ) * Y) ^ 3 / 3 + r2 * (Y ^ 3 - ((4 / 5 : ℝ) * Y) ^ 3) / 3 ≤
      ((4 / 5 : ℝ) ^ 3) * (r1 * ((4 / 5 : ℝ) * Y) ^ 3 / 3) := by
  have hY3 : 0 < Y ^ 3 := by positivity
  nlinarith [mul_nonneg hr1 hY3.le, mul_nonneg hr2 hY3.le, sub_nonneg.mpr hle]
end QW5CarrierDynT2
