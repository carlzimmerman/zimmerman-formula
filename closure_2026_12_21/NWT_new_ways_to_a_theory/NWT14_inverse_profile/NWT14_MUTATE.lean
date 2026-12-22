/-
NWT14 twin: altered statements that must not compile. T1 counts the gain h once (shown false in NWT14.lean). T2 drops the non-negativity of the steps.
T3 says the law adds LESS growth to the larger mass. T4 puts a floor under the line. Expected: exit 1, an error in each.
-/
import Mathlib

namespace NWT14M

/-- T1: h counted once -/
theorem certificate_once (w y m h : ℝ) (hm : y * m ≤ h) : 2 * (y * w) - y ^ 2 - h ≤ (w - m) ^ 2 := by
  nlinarith [sq_nonneg (w - m - y)]

/-- T2: steps of either sign -/
theorem capped_gain_any_sign (x1 x2 c1 c2 U g : ℝ) (hU : x1 + x2 ≤ U) (h1 : c1 ≤ g) (h2 : c2 ≤ g) (hg : 0 ≤ g) : c1 * x1 + c2 * x2 ≤ U * g := by
  nlinarith

noncomputable def F (M q : ℝ) : ℝ := M / 2 + Real.sqrt (M ^ 2 / 4 + M * q)

/-- T3: the sense of the growth turned round (M = 0, N = 1, q = 0, p = 2 gives 2 <= 1) -/
theorem F_supermodular_reversed : F 1 2 - F 0 2 ≤ F 1 0 - F 0 0 := by
  have h : Real.sqrt ((1:ℝ) ^ 2 / 4 + 1 * 2) = 3 / 2 := by rw [show ((1:ℝ) ^ 2 / 4 + 1 * 2) = (3 / 2) ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  have h0 : Real.sqrt ((1:ℝ) ^ 2 / 4 + 1 * 0) = 1 / 2 := by rw [show ((1:ℝ) ^ 2 / 4 + 1 * 0) = (1 / 2) ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  simp only [F, h, h0]
  norm_num

/-- T4 -/
theorem floor_under_line : (279.08 : ℝ) < 73.68 := by norm_num

end NWT14M
