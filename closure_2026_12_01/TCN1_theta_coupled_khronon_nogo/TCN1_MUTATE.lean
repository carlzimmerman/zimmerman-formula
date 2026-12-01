/-
TCN1 MUTATE twin: wrong versions of TCN1.lean's statements. Every theorem must fail to compile (exit 1).
  mu_ext plateau 1/24; floor 1/6; corrected kinetic with (4 - 3 beta); tachyon sign flipped; BPS with (4 - 3 beta).
-/
import Mathlib

theorem ext_high_wrong (x : ℝ) (hx : 0 < x) : x ^ 3 * (1 / (4 * x ^ 2)) - (x / 4 - 1 / 12) = 1 / 24 := by
  field_simp
  ring

theorem floor_wrong (C : ℝ) (h : 1 ≤ 4 * (1 / 2 : ℝ) / 3 + C / (1 / 2) ^ 2) : 1 / 6 ≤ C := by
  norm_num at h
  linarith

theorem kinetic_corrected_wrong (β p : ℝ) (hb : β ≠ 0) :
    4 * (4 * p / β + 3 * p) * p - β / 2 * (4 * p / β) ^ 2 - 6 * p ^ 2 = 2 * (4 - 3 * β) / β * p ^ 2 := by
  field_simp
  ring

theorem tachyon_wrong (β K k : ℝ) (hb : 0 < β) (hK : 0 < K) (hk : 0 < k) :
    0 < β * k ^ 2 * ((2 - 2) * k ^ 2 - K) / ((4 + 3 * β) * (2 * k ^ 2 + K)) := by
  apply div_pos
  · nlinarith
  · positivity

theorem bps_wrong (β α k : ℝ) (hb : 0 < β) (ha : α ≠ 0) (hk : k ≠ 0) :
    β * k ^ 2 * ((2 - α) * k ^ 2 - 0) / ((4 - 3 * β) * (α * k ^ 2 + 0))
      = (β / 2) / (3 * β / 2 + 2) * (2 / α - 1) * k ^ 2 := by
  field_simp
  ring
