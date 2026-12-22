import Mathlib
/-! False twin of HFL4.lean: every statement here is wrong and must not compile. -/
namespace HFL4twin
/-- wrong: 6 in place of 7 in the Laplacian of the stretched part -/
theorem T2_wrong (s r G : ℝ) (hs : s ≠ 0) (hr : r ≠ 0) :
    (2 - 5 * r ^ 2 / s + r ^ 4 / s ^ 2) * G + 2 / r * ((2 * r - r ^ 3 / s) * G) - 6 / r ^ 2 * (r ^ 2 * G) = (r ^ 2 / s ^ 2 - 6 / s) * (r ^ 2 * G) := by
  field_simp
  ring
/-- wrong: the slope does not drop out with the other sign -/
theorem T5_wrong (r w w1 : ℝ) : (3 / 2 * w - (1 - r ^ 2 / 3) * w1) + 1 / 3 * (r ^ 2 - 3) * w1 = 3 / 2 * w := by
  ring
/-- wrong: a layer read as a thread -/
theorem T6_wrong (s : ℝ) (hs : s ≠ 0) : -s * (-(1 / s)) / 3 = 2 / 3 := by
  field_simp
end HFL4twin
