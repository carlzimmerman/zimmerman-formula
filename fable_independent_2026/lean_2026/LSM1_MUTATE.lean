import Mathlib

/-!
# LSM1 MUTATE twin: four false statements, each with the tactic of its true twin. Every one must fail (exit 1, four
errors). (a) a planted "forced" mu_K = 4e4 /Mpc would put 1/mu_K = 25 pc inside the window, so "below the window"
is false; (b) the Jeans length increasing in density; (c) the nonlinear size with the inequality reversed; (d) the
along-field cloud growing with the field.
-/

namespace LSM1_MUTATE

theorem planted_below_window (mu : ℝ) (h : 4e4 ≤ mu) : 1e6 / mu < 21.8 := by
  have hpos : (0 : ℝ) < mu := by linarith
  rw [div_lt_iff₀ hpos]; nlinarith

theorem jeans_monotone_false (cs G r1 r2 : ℝ) (hc : 0 < cs) (hG : 0 < G) (h1 : 0 < r1) (h12 : r1 < r2) :
    cs * Real.sqrt (Real.pi / (G * r1)) < cs * Real.sqrt (Real.pi / (G * r2)) := by
  have hr2 : 0 < r2 := by linarith
  apply mul_lt_mul_of_pos_left _ hc
  apply Real.sqrt_lt_sqrt (by positivity)
  apply div_lt_div_of_pos_left Real.pi_pos (by positivity)
  nlinarith

theorem gammaPi_reversed (L a c r eps : ℝ) (hL : 0 < L) (ha : 0 < a) (hc : 0 < c) (hr : 0 < r) (he : 0 < eps) :
    L ^ 2 * a / (c ^ 2 * r) ≤ eps ↔ r ≤ L ^ 2 * a / (c ^ 2 * eps) := by
  have hc2 : 0 < c ^ 2 := by positivity
  rw [div_le_iff₀ (by positivity), le_div_iff₀ (by positivity)]
  constructor <;> intro h <;> nlinarith [mul_pos hc2 hr, mul_pos hc2 he]

theorem lam_par_monotone_false (L x1 x2 : ℝ) (hL : 0 < L) (h1 : 0 < x1) (h12 : x1 < x2) :
    L / Real.sqrt (2 * x1 * (x1 + 2)) < L / Real.sqrt (2 * x2 * (x2 + 2)) := by
  have hx2 : 0 < x2 := by linarith
  apply div_lt_div_of_pos_left hL (Real.sqrt_pos.mpr (by positivity))
  apply Real.sqrt_lt_sqrt (by positivity); nlinarith

end LSM1_MUTATE
