/-
PFT2 false twin: three false claims, each must fail to build (exactly 3 errors).
-/
import Mathlib

namespace PFT2M

-- false: at r = 0.99 the vector is NOT inside the old window
theorem old_window_captures_099 : (1 : ℝ) / (99 / 100) < (1 + 1 / 1000) ^ 2 := by
  norm_num

-- false: the window does not capture every r down to 0.9
theorem old_window_captures_09 (r : ℝ) (h1 : 9 / 10 ≤ r) (h2 : r ≤ 1) :
    1 / r < (1 + 1 / 1000) ^ 2 := by
  have hr : 0 < r := by linarith
  rw [div_lt_iff₀ hr]
  nlinarith

-- false: with d = 0.6 the rule f > 1/2 does not match f >= 1 - d
theorem separation_bad (f : ℝ) (hf : 1 - 3 / 5 ≤ f ∨ f ≤ 3 / 5) : (1 / 2 < f ↔ 1 - 3 / 5 ≤ f) := by
  constructor
  · intro h
    linarith
  · intro h
    linarith

end PFT2M
