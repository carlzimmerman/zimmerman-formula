import Mathlib
-- BHS1 A2 MUTATE twin: each statement is false; the file must fail (exit 1, 5 errors).
namespace BHS1M2
-- uniform drift on the deep tail (k = 2)
theorem m1 : (1:ℝ) * (1 + 1 - 2) = 2 := by norm_num
-- deep roots include s = 1
theorem m2 (s : ℝ) : s * (s + 1 - 2) = 2 ↔ s = 1 ∨ s = -1 := by
  constructor
  · intro h; left; nlinarith [h]
  · rintro (h | h) <;> subst h <;> norm_num
-- junction sign with (1 + sigma_P)
theorem m3 (dsh dsf dph dpf dPhih dPhif mp r sP : ℝ) (hr : r ≠ 0)
    (hheld : dsh = sP * dph) (hfree : dsf = sP * dpf) (hp : dpf = dph - mp / r ^ 2)
    (hPh : dPhih = dsh) (hPf : dPhif = dPhih - mp / r ^ 2) :
    dsf - dPhif = (1 + sP) * (mp / r ^ 2) := by
  rw [hfree, hp, hPf, hPh, hheld]; ring
-- zero acceleration at h^2 r0^3 = 2
theorem m4 (h r0 : ℝ) (hr0 : 0 < r0) (hh : h ^ 2 * r0 ^ 3 = 2) : 1 / r0 ^ 2 - h ^ 2 * r0 = 0 := by
  have : h ^ 2 * r0 = 1 / r0 ^ 2 := by field_simp; nlinarith [hh]
  linarith
-- deep peak at x^3 = 1/2
theorem m5 (x : ℝ) : 1 - x ^ 3 = (3 / 2) * x ^ 3 ↔ x ^ 3 = 1 / 2 := by
  constructor <;> intro h <;> linarith
end BHS1M2
