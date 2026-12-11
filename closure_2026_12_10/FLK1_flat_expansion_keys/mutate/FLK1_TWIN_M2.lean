import FLK1

/-! FLK1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open FLK1 Set

/-- M2 (planted): the power key's second derivative positive at rest for 1 ≤ n -/
theorem M2_convex_at_rest (n : ℕ) (c : ℝ) (hc : 0 < c) (hn : 1 ≤ n) :
    0 < c * (2 * (n : ℝ) + 2) * (2 * (n : ℝ) + 1) * (0 : ℝ) ^ (2 * n) := by
  have hn0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  exact power_key_convex_off_rest n c hc (x := 0) (by norm_num)
