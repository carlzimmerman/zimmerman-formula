import Mathlib
/-! Twin: altered statements, both must fail (each is proved false in SYN11A.lean). -/
theorem m1 (x : ℝ) (hx : 0 ≤ x) : 3 * x / (2 * (1 + x) ^ 2) - 1 / 2 ≤ -(1 / 4) := by
  have h : 0 < 2 * (1 + x) ^ 2 := by positivity
  have h2 : 3 * x / (2 * (1 + x) ^ 2) ≤ 1 / 4 := by
    rw [div_le_iff₀ h]; nlinarith [sq_nonneg (x - 1)]
  linarith
theorem m2 (n s : ℝ) (hn : 1 ≤ n) (hs : 0 ≤ s) :
    0 < 1 - 2 * n ^ 2 * s / (4 / 3 + n * (n - 1) * s) ↔ n * (n + 1) / 2 * s < 1 := by
  have h1 : 0 ≤ n * (n - 1) * s := mul_nonneg (mul_nonneg (by linarith) (by linarith)) hs
  have h : 0 < 4 / 3 + n * (n - 1) * s := by linarith
  rw [sub_pos, div_lt_one h]
  constructor <;> intro H <;> nlinarith
