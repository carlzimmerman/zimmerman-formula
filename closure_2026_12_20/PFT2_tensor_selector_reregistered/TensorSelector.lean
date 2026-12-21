/-
PFT2 certificate (FROZEN_CRITERIA.md, Lean (a)-(c)). Physics premises enter as explicit hypotheses; no axioms declared.
(a) for 999/1000 <= r <= 1, 1/r < (1 + 1/1000)^2: a mode with v^2 = 1/r sits inside the old 1e-3 speed window.
(b) for r = 99/100, 1/r > (1 + 1/1000)^2: at eta/gamma_L = 0.99 the old window excludes the vector.
(c) separation: if every weight is >= 1 - d or <= d with d < 1/2, then f > 1/2 holds exactly when f >= 1 - d.
-/
import Mathlib

namespace PFT2

theorem old_window_captures (r : ℝ) (h1 : 999 / 1000 ≤ r) (_h2 : r ≤ 1) :
    1 / r < (1 + 1 / 1000) ^ 2 := by
  have hr : 0 < r := by linarith
  rw [div_lt_iff₀ hr]
  nlinarith

theorem old_window_excludes_at_099 : (1 + 1 / 1000 : ℝ) ^ 2 < 1 / (99 / 100) := by
  norm_num

theorem separation (f d : ℝ) (hd : d < 1 / 2) (hf : 1 - d ≤ f ∨ f ≤ d) :
    (1 / 2 < f ↔ 1 - d ≤ f) := by
  constructor
  · intro h
    rcases hf with hf | hf
    · exact hf
    · linarith
  · intro h
    linarith

end PFT2

#print axioms PFT2.old_window_captures
#print axioms PFT2.old_window_excludes_at_099
#print axioms PFT2.separation
