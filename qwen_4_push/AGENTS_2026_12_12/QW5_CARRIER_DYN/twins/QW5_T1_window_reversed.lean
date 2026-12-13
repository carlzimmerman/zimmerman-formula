import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
-- TWIN (must FAIL on content): the two-shell carrier window with the inequality REVERSED.
-- The lane's theorem is  s^3 C(Y) <= C(sY); flipping it is false whenever rho2 = rho1 > 0.
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
namespace QW5CarrierDynT1
theorem window_reversed {s Y r1 r2 : ℝ} (hs0 : 0 < s) (hs1 : s < 1) (hY : 0 < Y)
    (hr1 : 0 ≤ r1) (hr2 : 0 ≤ r2) (hle : r2 ≤ r1) :
    r1 * (s * Y) ^ 3 / 3 + r2 * (Y ^ 3 - (s * Y) ^ 3) / 3 ≤
      s ^ 3 * (r1 * (s * Y) ^ 3 / 3 + r2 * (Y ^ 3 - (s * Y) ^ 3) / 3) := by
  have hY3 : 0 < Y ^ 3 := by positivity
  have hs3 : 0 < s ^ 3 := by positivity
  have hlt : s ^ 3 < 1 := by nlinarith [sq_pos_of_pos hs0]
  have hp : (0 : ℝ) ≤ s ^ 3 * Y ^ 3 * (1 - s ^ 3) / 3 := by
    have h1 : (0 : ℝ) < 1 - s ^ 3 := by linarith
    positivity
  have key : r2 * (s ^ 3 * Y ^ 3 * (1 - s ^ 3) / 3) ≤ r1 * (s ^ 3 * Y ^ 3 * (1 - s ^ 3) / 3) :=
    mul_le_mul_of_nonneg_right hle hp
  nlinarith [key]
end QW5CarrierDynT1
