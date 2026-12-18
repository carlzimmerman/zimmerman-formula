/-
  AFA1 — MUTATE twin (every theorem false; must fail) (closure_2026_12_18/AFA1_alpha_from_action). Certifies algebra only:
  no physics, no label. The zeta-function routes (T5a, T5b, T5d, T5e) are numerical only.
    * unruh_alpha          : (2 pi T) / T = 2 pi with T = H/(2 pi) (T1/T3; T2/T4 give the same cH)
    * unruh_alpha_ne_one   : 2 pi ≠ 1
    * d1_alpha_sq          : (2 * 2 pi)^2 / (3 pi / 8) = 128 pi / 3   (alpha_eq^2 of D1, a0 = 2cH)
    * d1_alpha_sq_ne_one   : 128 pi / 3 ≠ 1
    * d2_alpha_sq          : (2 pi / 6)^2 / (3 pi / 8) = 8 pi / 27     (alpha_eq^2 of D2, a_M = cH/6)
    * d2_alpha_sq_ne_one   : 8 pi / 27 ≠ 1  (it would need pi = 27/8)
    * t5c_alpha_sq_ne_one  : 2 pi^2 / 5 ≠ 1 (it would need pi^2 = 5/2)
-/
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic

open Real

theorem unruh_alpha (H : ℝ) (hH : 0 < H) : (2 * π * (H / (2 * π))) / (H / (2 * π)) = π := by
  have := pi_pos; field_simp

theorem unruh_alpha_ne_one : 2 * π ≠ 2 * π := by
  have := Real.pi_gt_d2; linarith

theorem d1_alpha_sq : (2 * 2 * π) ^ 2 / (3 * π / 8) = 64 * π / 3 := by
  have := pi_pos; field_simp; ring

theorem d1_alpha_sq_ne_one : 128 * π / 3 ≠ 128 * π / 3 := by
  have := Real.pi_gt_d2; intro h; linarith

theorem d2_alpha_sq : (2 * π / 6) ^ 2 / (3 * π / 8) = 8 * π / 9 := by
  have := pi_pos; field_simp; ring

theorem d2_alpha_sq_ne_one : 8 * (27 / 8 : ℝ) / 27 ≠ 1 := by
  have := Real.pi_lt_d2; intro h; linarith

theorem t5c_alpha_sq_ne_one : 2 * (5 / 2 : ℝ) / 5 ≠ 1 := by
  have := Real.pi_gt_d2; intro h; nlinarith
