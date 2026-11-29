/-
DEC1 MUTATE twin (2026-11-23): false versions of the key identities. This file MUST FAIL to compile.
  M1 re-coupled saturation without the max: N + (L - N)_+ = L for every N (false when N > L: excess dust).
  M2 keyless field counted once at N = 0 and N = L with L = 1 (false: forces L = 0).
  M3 a lensing field part with no cone split (B = 1): (A a - 1)/(A b) = a/b (false).
  M4 the slaved P stops demanding charge beyond x_s (Q_P falls with r) (false).
kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

namespace DEC1_MUTATE

theorem M1_no_max (N L : ℝ) : N + max (L - N) 0 = L := by
  rcases le_total L N with h | h
  · rw [max_eq_right (by linarith : L - N ≤ 0)]; linarith
  · rw [max_eq_left (by linarith : (0:ℝ) ≤ L - N)]; ring

theorem M2_keyless (F L : ℝ) (h0 : F + 0 = L) (h1 : F + L = L) : L = 1 := by linarith

theorem M3_no_split (A a b : ℝ) (hA : 0 < A) (hb : 0 < b) : (A * a - 1) / (A * b) = a / b := by
  rw [div_eq_div_iff (mul_pos hA hb).ne' hb.ne']; ring

theorem M4_falls (S r1 r2 : ℝ) (hS : 0 < S) (h1 : 0 < r1) (h12 : r1 < r2) :
    (1 + S) * r2 ^ 2 / (r2 ^ 2 + 1 + S) < (1 + S) * r1 ^ 2 / (r1 ^ 2 + 1 + S) := by
  have p1 : 0 < r1 ^ 2 + 1 + S := by positivity
  have p2 : 0 < r2 ^ 2 + 1 + S := by positivity
  rw [div_lt_div_iff₀ p2 p1]
  nlinarith

end DEC1_MUTATE
