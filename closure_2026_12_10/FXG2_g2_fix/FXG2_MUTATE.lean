/-
FXG2 MUTATE twin: planted wrong constants. Every theorem below is FALSE and must fail to compile (exit != 0).
Compile from fable_independent_2026/lean_2026:  lake env lean ../../closure_2026_12_10/FXG2_g2_fix/FXG2_MUTATE.lean
-/
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

namespace FXG2_MUTATE

/-- M1: the alt a0 above the binaries' field (false: 1.1312e-10 < 1.9e-10). -/
theorem m1_alt_a0_above_binaries : (19 : ℝ) / 10 ^ 11 < 11312 / 10 ^ 14 := by norm_num

/-- M2: the excess capped at x^2 / 4 at x = 1/10 (false: f(1/10) ~ 4.99e-3 > 2.5e-3). -/
theorem m2_cap_quarter : Real.cos (1 / 10) + 1 / 10 * Real.sin (1 / 10) - 1 ≤ (1 / 10 : ℝ) ^ 2 / 4 := by
  have hx : |(1 / 10 : ℝ)| ≤ 1 := by norm_num [abs_of_nonneg]
  have hc := Real.cos_bound hx
  have hs := Real.sin_bound hx
  nlinarith [abs_le.mp hc, abs_le.mp hs]

/-- M3: Pal 4's tide above the binaries' (false: 1.479e-27 > 1.66e-28). -/
theorem m3_pal4_tide_above : (147 : ℝ) / 10 ^ 29 ≤ 166 / 10 ^ 30 := by norm_num

end FXG2_MUTATE
