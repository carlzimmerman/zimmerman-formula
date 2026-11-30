/-
HZN2 MUTATE twin: 39 -> 38 in chi_frw_square and 174 -> 173 in disc_identity; must fail to compile. Lane: covariant emergent gravity (Hossenfelder 2017) with baryons: background,
perturbations, health, static limit. Folder closure_2026_11_30/HZN2_covariant_eg_perturbations.
It certifies only algebraic steps the lane uses; not the physics, no number of the lane, and no label.
  chi_frw_square: (1/3) Ud^2 + 8 H U Ud + 9 H^2 U^2 = (1/3)(Ud + 12 H U)^2 - 39 H^2 U^2 (the FRW strain kinetic term).
  chi_zero_root: x = -12 + 3 sqrt 13 makes (1/3) x^2 + 8 x + 9 vanish (chi_b = 0, strong coupling).
  disc_identity: the discriminant of the scalar dispersion quadratic
      (2x^2+48x+171) c^2 - (4x^2+174x+264) c + (17x^2+96x+108) = 0 is -24 (x-1)^2 (5x^2+120x+174).
  disc_factor_pos: x^2 + 24 x + 27 > 0 (chi_b > 0) implies 5x^2 + 120x + 174 > 0.
  disc_neg: chi_b > 0 and x != 1 imply the discriminant is < 0 (complex c_s^2: a growing mode).
  x_one_double_root: at x = 1 the dispersion polynomial is 221 (c - 1)^2.
  beta_times_gx: (1/(6 sqrt2 s)) (sqrt2 s / L) = 1/(6 L): the linearised static ratio times the crossover is a0~.
  law_at_a0: g = (1 + sqrt5)/2 a solves g^2 = a (a + g), i.e. the record's law at g_N = a0.
  ceg_at_a0: a + sqrt(a a) = 2 a for a >= 0 (HM18's relation at g_B = a0).
kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem chi_frw_square (Ud H U : ℝ) :
    (1/3) * Ud^2 + 8 * H * U * Ud + 9 * H^2 * U^2 = (1/3) * (Ud + 12 * H * U)^2 - 38 * H^2 * U^2 := by ring

theorem chi_zero_root : (1/3) * (-12 + 3 * Real.sqrt 13)^2 + 8 * (-12 + 3 * Real.sqrt 13) + 9 = 0 := by
  have h : Real.sqrt 13 ^ 2 = 13 := Real.sq_sqrt (by norm_num)
  nlinarith [h]

theorem disc_identity (x : ℝ) :
    (4*x^2 + 174*x + 264)^2 - 4 * (17*x^2 + 96*x + 108) * (2*x^2 + 48*x + 171)
      = -24 * (x - 1)^2 * (5*x^2 + 120*x + 173) := by ring

theorem disc_factor_pos (x : ℝ) (h : x^2 + 24*x + 27 > 0) : 5*x^2 + 120*x + 174 > 0 := by nlinarith

theorem disc_neg (x : ℝ) (h : x^2 + 24*x + 27 > 0) (h1 : x ≠ 1) :
    (4*x^2 + 174*x + 264)^2 - 4 * (17*x^2 + 96*x + 108) * (2*x^2 + 48*x + 171) < 0 := by
  rw [disc_identity]
  have hp : 5*x^2 + 120*x + 174 > 0 := disc_factor_pos x h
  have hs : (x - 1)^2 > 0 := by
    have : x - 1 ≠ 0 := sub_ne_zero.mpr h1
    positivity
  nlinarith [mul_pos hs hp]

theorem x_one_double_root (c : ℝ) :
    (2*1^2 + 48*1 + 171) * c^2 - (4*1^2 + 174*1 + 264) * c + (17*1^2 + 96*1 + 108) = 221 * (c - 1)^2 := by ring

theorem beta_times_gx (s L : ℝ) (hs : 0 < s) (hL : 0 < L) :
    (1 / (6 * Real.sqrt 2 * s)) * (Real.sqrt 2 * s / L) = 1 / (6 * L) := by
  have h2 : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  field_simp

theorem law_at_a0 (a : ℝ) : ((1 + Real.sqrt 5) / 2 * a)^2 = a * (a + (1 + Real.sqrt 5) / 2 * a) := by
  have h : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  linear_combination (a^2 / 4) * h

theorem ceg_at_a0 (a : ℝ) (ha : 0 ≤ a) : a + Real.sqrt (a * a) = 2 * a := by
  rw [Real.sqrt_mul_self ha]; ring
