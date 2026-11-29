/-
HRE1 MUTATE twin (must FAIL to compile). False versions of the lane's key steps:
  M1 gate zero with POSITIVE skin charge (the sign of G3 flipped).
  M2 MT2, tension sign flipped (slaving P antiparallel to g): the T-S implication with the flipped identity,
     -(M' r^4 + 2 M^2 r) <= 0  ->  M' ((r^2+M)^2 + r^4) + 2 M^2 r < 0, which is false (M' = 0).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace HRE1_MUTATE

theorem M1_gate_zero_positive (a s N : ℝ) (hs : 0 < s) (ha : 0 < a)
    (h0 : a ^ 2 + 2 * a * N / s + N ^ 2 / s ^ 2 = 0) : 0 < N := by
  have hs0 : s ≠ 0 := ne_of_gt hs
  have e : a ^ 2 + 2 * a * N / s + N ^ 2 / s ^ 2 = (a + N / s) ^ 2 := by field_simp; ring
  rw [e] at h0
  have h1 : a + N / s = 0 := pow_eq_zero_iff (n := 2) (by norm_num) |>.mp h0
  have h2 : N = -(a * s) := by field_simp at h1; linarith
  rw [h2]; have := mul_pos ha hs; linarith

theorem M2_flipped_tension (r M Mp : ℝ) (hr : 0 < r) (hM : 0 < M)
    (hdiv : -(Mp * r ^ 4 + 2 * M ^ 2 * r) ≤ 0) :
    Mp * ((r ^ 2 + M) ^ 2 + r ^ 4) + 2 * M ^ 2 * r < 0 := by
  have hr4 : 0 < r ^ 4 := by positivity
  have h2 : 0 < 2 * M ^ 2 * r := by positivity
  nlinarith

end HRE1_MUTATE
