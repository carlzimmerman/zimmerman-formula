import Mathlib

/-! NWT26 twin: altered statements; every one must fail. `NWT26.lean` proves each of them false (`m1_false` to `m3_false`). -/

namespace NWT26M
open Real

/-- M1: health for every positive λ, without the bound. -/
theorem m1 (n l e K eta x y : ℝ) (hl : 0 < l) (he : 0 < e) (hK : 0 < K) (hne : x ≠ 0 ∨ y ≠ 0) :
    0 < l * x ^ 2 + n * (n - 1) / 2 * (e * eta ^ 2) * x ^ 2 + 2 * n * e * K * eta * x * y + e * K ^ 2 * y ^ 2 := by
  have id : l * x ^ 2 + n * (n - 1) / 2 * (e * eta ^ 2) * x ^ 2 + 2 * n * e * K * eta * x * y + e * K ^ 2 * y ^ 2
      = e * (K * y + n * eta * x) ^ 2 + (l - n * (n + 1) / 2 * (e * eta ^ 2)) * x ^ 2 := by ring
  rw [id]
  have d : 0 < l - n * (n + 1) / 2 * (e * eta ^ 2) := by linarith
  positivity

/-- M2: the uniform equation solved with eta not positive. -/
theorem m2 : ∃ eta : ℝ, eta ≤ 0 ∧ (1 : ℝ) * eta = 1 * exp (-eta) := ⟨0, le_refl _, by simp⟩

/-- M3: the bound carried to earlier times instead of later ones. -/
theorem m3 (n : ℕ) (xi m E E1 : ℝ) (hxi : 0 ≤ xi) (hE : 1 ≤ E) (hE1 : E1 ≤ E) (h : xi * E1 ^ n ≤ m) : xi * E ^ n ≤ m :=
  le_trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by linarith) hE1 n) hxi) h

end NWT26M
