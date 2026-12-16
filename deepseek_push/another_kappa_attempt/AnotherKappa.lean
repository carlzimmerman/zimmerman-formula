/-
  ANOTHER_KAPPA — Lean certificate: the statistical-moment landing and the rational-count
  obstruction.

  Lane `deepseek_push/another_kappa_attempt`. Information only: adopts nothing, changes no gate
  word; kappa = 1/2, 5.41 and L* remain FITTED; footings are never pooled.

  SCOPE. This file certifies the MATHEMATICS of the lane's exact identities and of the
  rational-count obstruction. It does NOT certify that P-G (the Gaussian thermal-fluctuation
  principle: the vacuum acceleration field is an isotropic 3D Gaussian whose mean magnitude is
  the de Sitter thermal acceleration a_T = k_B T_dS c / hbar, and whose rms is the MOND scale a0)
  is a law of nature: P-G is a named statistical premise, not derived from the v3s action. The
  law's kappa = 1/2 therefore remains FITTED.

  Proved here (sorry-free; axioms subset {propext, Classical.choice, Quot.sound}):

  * `thermal_form_not_half` — the de Sitter thermal coefficient sqrt(8 pi/3)/(2 pi) = 0.460659
    is not 1/2 (equality would force pi = 8/3, contradicting `irrational_pi`).
  * `maxwell_landing` — the exact landing: sqrt(8 pi/3)/(2 pi) * sqrt(3 pi/8) = 1/2.
  * `no_rational_count` — the rational-count obstruction: for integers p, q > 0,
    (p/q) * sqrt(8 pi/3) != 1/2. Any rational "count" N in kappa = N Z fails.
  * `target_N_sq`, `target_N_alt`, `target_N_relation` — the target factor
    N* = sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt pi), with 32 pi N*^2 = 3.
  * `gauss_radial_moment_one`, `gauss_radial_moment_two` — the 3D Gaussian radial moments
    integral_0^infty x^3 exp(-x^2/2) dx = 2 and integral_0^infty x^4 exp(-x^2/2) dx = 3 sqrt(2 pi)/2.
  * `gauss_mean_abs`, `gauss_mean_sq`, `gauss_rms_over_mean` — for the standard 3D Gaussian
    E|X| = sqrt(8/pi), E|X|^2 = 3, rms/mean = sqrt(3 pi/8).
  * `maxwell_landing_from_moments` — the landing with the Gaussian moment ratio:
    sqrt(8 pi/3)/(2 pi) * (sqrt 3 / sqrt(8/pi)) = 1/2.

  Not formalised here (script-level, `kappa3_checks.py` C4/C7/C8): the classification of
  N = alpha pi^m (which rests on pi's transcendence, not in this Mathlib) and the d-dimensional
  Gaussian / alternative-distribution tables.
-/

import Mathlib.Analysis.Real.Pi.Irrational
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
import Mathlib.MeasureTheory.Integral.IntegralEqImproper

open MeasureTheory Real Set

/-- The de Sitter thermal coefficient sqrt(8 pi / 3) / (2 pi) is not 1/2. -/
theorem thermal_form_not_half :
    Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) ≠ 1 / 2 := by
  intro h
  have hsqrt : Real.sqrt (8 * Real.pi / 3) = Real.pi := by
    have h2 := (div_eq_iff (by positivity : (2 * Real.pi) ≠ 0)).mp h
    linarith [h2]
  have hsq : Real.pi ^ 2 = 8 * Real.pi / 3 := by
    nth_rw 1 [← hsqrt]
    rw [pow_two, Real.mul_self_sqrt (by positivity)]
  have hfac : Real.pi * (Real.pi - 8 / 3) = 0 := by nlinarith [hsq]
  rcases mul_eq_zero.mp hfac with h0 | h8
  · exact Real.pi_ne_zero h0
  · have hpi83 : Real.pi = 8 / 3 := by linarith
    exact irrational_pi ⟨(8 : ℚ) / 3, by
      rw [Rat.cast_div, Rat.cast_ofNat]
      linarith⟩

/-- The exact landing: the thermal coefficient times the 3D Maxwell rms/mean ratio is 1/2. -/
theorem maxwell_landing :
    Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) * Real.sqrt (3 * Real.pi / 8) = 1 / 2 := by
  have hprod : Real.sqrt (8 * Real.pi / 3) * Real.sqrt (3 * Real.pi / 8) = Real.pi := by
    rw [← Real.sqrt_mul (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)]
    have hinside : (8 * Real.pi / 3) * (3 * Real.pi / 8) = Real.pi ^ 2 := by ring
    rw [hinside, Real.sqrt_sq_eq_abs, abs_of_pos Real.pi_pos]
  have hl : Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) * Real.sqrt (3 * Real.pi / 8)
      = (Real.sqrt (8 * Real.pi / 3) * Real.sqrt (3 * Real.pi / 8)) / (2 * Real.pi) := by ring
  rw [hl, hprod]
  field_simp [Real.pi_ne_zero]

/-- The target factor squared: (sqrt(3/(32 pi)))^2 = 3/(32 pi). -/
theorem target_N_sq :
    (Real.sqrt (3 / (32 * Real.pi))) ^ 2 = 3 / (32 * Real.pi) := by
  rw [Real.sq_sqrt (by positivity)]

/-- The target factor in its 1/sqrt(pi) form: sqrt(3/(32 pi)) = sqrt(6)/(8 sqrt(pi)). -/
theorem target_N_alt :
    Real.sqrt (3 / (32 * Real.pi)) = Real.sqrt 6 / (8 * Real.sqrt Real.pi) := by
  rw [Real.sqrt_eq_iff_eq_sq (by positivity) (by positivity)]
  rw [div_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 6), Real.sq_sqrt Real.pi_pos.le]
  field_simp [Real.pi_ne_zero]
  ring

/-- The minimal polynomial relation of the target factor over Q(pi): 32 pi N*^2 = 3. -/
theorem target_N_relation :
    32 * Real.pi * (Real.sqrt (3 / (32 * Real.pi))) ^ 2 = 3 := by
  rw [target_N_sq]
  field_simp [Real.pi_ne_zero]

/-- The rational-count obstruction: no positive rational N has N * sqrt(8 pi/3) = 1/2. -/
theorem no_rational_count (p q : ℕ) (hp : p ≠ 0) (hq : q ≠ 0) :
    ((p : ℝ) / (q : ℝ)) * Real.sqrt (8 * Real.pi / 3) ≠ 1 / 2 := by
  intro h
  have hpR : (p : ℝ) ≠ 0 := by exact_mod_cast hp
  have hqR : (q : ℝ) ≠ 0 := by exact_mod_cast hq
  have hsq : ((p : ℝ) / (q : ℝ)) ^ 2 * (8 * Real.pi / 3) = 1 / 4 := by
    have h0 : (((p : ℝ) / (q : ℝ)) * Real.sqrt (8 * Real.pi / 3)) ^ 2
        = ((p : ℝ) / (q : ℝ)) ^ 2 * (Real.sqrt (8 * Real.pi / 3)) ^ 2 := by rw [mul_pow]
    have h1 : (Real.sqrt (8 * Real.pi / 3)) ^ 2 = 8 * Real.pi / 3 :=
      Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 8 * Real.pi / 3)
    have h2 := congrArg (fun x : ℝ => x ^ 2) h
    rw [h0, h1] at h2
    norm_num at h2
    exact h2
  have hpi : Real.pi = 3 * (q : ℝ) ^ 2 / (32 * (p : ℝ) ^ 2) := by
    field_simp [hpR, hqR] at hsq
    field_simp [hpR]
    nlinarith [hsq]
  exact irrational_pi ⟨(3 * (q : ℚ) ^ 2) / (32 * (p : ℚ) ^ 2), by
    rw [Rat.cast_div, Rat.cast_mul, Rat.cast_pow, Rat.cast_ofNat, Rat.cast_mul,
      Rat.cast_ofNat, Rat.cast_pow, Rat.cast_natCast, Rat.cast_natCast]
    linarith⟩

/-- First 3D Gaussian radial moment: integral_0^infty x^3 exp(-x^2/2) dx = 2. -/
theorem gauss_radial_moment_one :
    ∫ x in Set.Ioi (0 : ℝ), x ^ 3 * Real.exp (-x ^ 2 / 2) = 2 := by
  have h := integral_comp_rpow_Ioi_of_pos
    (g := fun y : ℝ => (1 / 2 : ℝ) * y * Real.exp (-(1 / 2) * y)) (p := 2) (by norm_num)
  have h1 : (∫ x in Set.Ioi (0 : ℝ), x ^ 3 * Real.exp (-x ^ 2 / 2))
      = ∫ y in Set.Ioi (0 : ℝ), (1 / 2 : ℝ) * y * Real.exp (-(1 / 2) * y) := by
    rw [← h]
    apply setIntegral_congr_fun measurableSet_Ioi
    intro x hx
    simp only [smul_eq_mul]
    have hd : (2 : ℝ) - 1 = 1 := by norm_num
    rw [hd, Real.rpow_one, Real.rpow_two]
    ring_nf
  rw [h1]
  have hc : (∫ y in Set.Ioi (0 : ℝ), (1 / 2 : ℝ) * y * Real.exp (-(1 / 2) * y))
      = (1 / 2 : ℝ) * ∫ y in Set.Ioi (0 : ℝ), y * Real.exp (-(1 / 2) * y) := by
    rw [← integral_const_mul]
    apply setIntegral_congr_fun measurableSet_Ioi
    intro y hy
    ring
  rw [hc]
  have hinter : (∫ t in Set.Ioi (0 : ℝ), t * Real.exp (-(1 / 2 * t))) = 4 := by
    have h3 := integral_rpow_mul_exp_neg_mul_Ioi (a := 2) (r := 1 / 2) (by norm_num) (by norm_num)
    have hG2 : Real.Gamma 2 = 1 := by simpa using Real.Gamma_nat_eq_factorial 1
    rw [hG2] at h3
    norm_num at h3
    exact h3
  have hexp : ∀ y : ℝ, Real.exp (-(1 / 2) * y) = Real.exp (-(1 / 2 * y)) := by
    intro y
    rw [show -(1 / 2 : ℝ) * y = -(1 / 2 * y) by ring]
  simp_rw [hexp]
  rw [hinter]
  norm_num

/-- Second 3D Gaussian radial moment: integral_0^infty x^4 exp(-x^2/2) dx = 3 sqrt(2 pi)/2. -/
theorem gauss_radial_moment_two :
    ∫ x in Set.Ioi (0 : ℝ), x ^ 4 * Real.exp (-x ^ 2 / 2) = 3 * Real.sqrt (2 * Real.pi) / 2 := by
  have h := integral_comp_rpow_Ioi_of_pos
    (g := fun y : ℝ => (1 / 2 : ℝ) * y ^ (3 / 2 : ℝ) * Real.exp (-(1 / 2) * y)) (p := 2)
    (by norm_num)
  have h1 : (∫ x in Set.Ioi (0 : ℝ), x ^ 4 * Real.exp (-x ^ 2 / 2))
      = ∫ y in Set.Ioi (0 : ℝ), (1 / 2 : ℝ) * y ^ (3 / 2 : ℝ) * Real.exp (-(1 / 2) * y) := by
    rw [← h]
    apply setIntegral_congr_fun measurableSet_Ioi
    intro x hx
    simp only [smul_eq_mul]
    have hd : (2 : ℝ) - 1 = 1 := by norm_num
    rw [hd, Real.rpow_one, Real.rpow_two]
    have hmul : (x ^ 2) ^ (3 / 2 : ℝ) = x ^ 3 := by
      rw [← Real.rpow_two x, ← Real.rpow_mul (le_of_lt hx) (2 : ℝ) (3 / 2 : ℝ)]
      norm_num
    rw [hmul]
    ring_nf
  rw [h1]
  have hc : (∫ y in Set.Ioi (0 : ℝ), (1 / 2 : ℝ) * y ^ (3 / 2 : ℝ) * Real.exp (-(1 / 2) * y))
      = (1 / 2 : ℝ) * ∫ y in Set.Ioi (0 : ℝ), y ^ (3 / 2 : ℝ) * Real.exp (-(1 / 2) * y) := by
    rw [← integral_const_mul]
    apply setIntegral_congr_fun measurableSet_Ioi
    intro y hy
    ring
  rw [hc]
  have h3 := integral_rpow_mul_exp_neg_mul_Ioi (a := 5 / 2) (r := 1 / 2) (by norm_num) (by norm_num)
  have hG5 : Real.Gamma (5 / 2) = 3 * Real.sqrt Real.pi / 4 := by
    have := Real.Gamma_nat_add_one_add_half 1
    norm_num at this
    simpa using this
  have hpow : (2 : ℝ) ^ (5 / 2 : ℝ) = 4 * Real.sqrt 2 := by
    rw [show (5 / 2 : ℝ) = 2 + 1 / 2 by norm_num, Real.rpow_add (by norm_num : (0 : ℝ) < 2)]
    have h2 : (2 : ℝ) ^ (2 : ℝ) = 4 := by
      rw [Real.rpow_two]
      norm_num
    have hhalf : (2 : ℝ) ^ (1 / 2 : ℝ) = Real.sqrt 2 := by
      rw [← Real.sqrt_eq_rpow]
    rw [h2, hhalf]
  have h3' : (∫ t in Set.Ioi (0 : ℝ), t ^ (3 / 2 : ℝ) * Real.exp (-(1 / 2 * t))) = 3 * Real.sqrt (2 * Real.pi) := by
    have hd : (5 / 2 : ℝ) - 1 = 3 / 2 := by norm_num
    rw [hd, hG5] at h3
    have hinv : (1 / (1 / 2) : ℝ) = 2 := by norm_num
    rw [hinv, hpow] at h3
    have hsqrt : Real.sqrt 2 * Real.sqrt Real.pi = Real.sqrt (2 * Real.pi) := by
      rw [Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2)]
    rw [h3]
    calc (4 * Real.sqrt 2 * (3 * Real.sqrt Real.pi / 4) : ℝ)
        = 3 * (Real.sqrt 2 * Real.sqrt Real.pi) := by ring
      _ = 3 * Real.sqrt (2 * Real.pi) := by rw [hsqrt]
  have hexp : ∀ t : ℝ, Real.exp (-(1 / 2) * t) = Real.exp (-(1 / 2 * t)) := by
    intro t
    rw [show -(1 / 2 : ℝ) * t = -(1 / 2 * t) by ring]
  simp_rw [hexp]
  rw [h3']
  ring

/-- The standard 3D Gaussian mean magnitude: 4 pi / ((2 pi) sqrt(2 pi)) * int x^3 e^{-x^2/2} = sqrt(8/pi). -/
theorem gauss_mean_abs :
    4 * Real.pi / ((2 * Real.pi) * Real.sqrt (2 * Real.pi))
      * (∫ x in Set.Ioi (0 : ℝ), x ^ 3 * Real.exp (-x ^ 2 / 2)) = Real.sqrt (8 / Real.pi) := by
  have hm1 := gauss_radial_moment_one
  rw [hm1]
  have h2pi : Real.sqrt (2 * Real.pi) ≠ 0 := by positivity
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hsimp : 4 * Real.pi / ((2 * Real.pi) * Real.sqrt (2 * Real.pi)) * 2
      = 4 / Real.sqrt (2 * Real.pi) := by
    field_simp [hpi, h2pi]
  rw [hsimp]
  have hsq : 8 / Real.pi = (4 / Real.sqrt (2 * Real.pi)) * (4 / Real.sqrt (2 * Real.pi)) := by
    rw [div_mul_div_comm, Real.mul_self_sqrt (by positivity)]
    field_simp [hpi]
    ring
  exact ((Real.sqrt_eq_iff_mul_self_eq (by positivity) (by positivity)).mpr hsq).symm

/-- The standard 3D Gaussian mean square: 4 pi / ((2 pi) sqrt(2 pi)) * int x^4 e^{-x^2/2} = 3. -/
theorem gauss_mean_sq :
    4 * Real.pi / ((2 * Real.pi) * Real.sqrt (2 * Real.pi))
      * (∫ x in Set.Ioi (0 : ℝ), x ^ 4 * Real.exp (-x ^ 2 / 2)) = 3 := by
  have hm2 := gauss_radial_moment_two
  rw [hm2]
  have h2pi : Real.sqrt (2 * Real.pi) ≠ 0 := by positivity
  field_simp [Real.pi_ne_zero, h2pi]
  ring

/-- The 3D Maxwell rms-to-mean ratio: sqrt(3)/sqrt(8/pi) = sqrt(3 pi/8). -/
theorem gauss_rms_over_mean :
    Real.sqrt 3 / Real.sqrt (8 / Real.pi) = Real.sqrt (3 * Real.pi / 8) := by
  have hsq : 3 * Real.pi / 8 = (Real.sqrt 3 / Real.sqrt (8 / Real.pi)) ^ 2 := by
    rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3), Real.sq_sqrt (by positivity)]
    field_simp [Real.pi_ne_zero]
  exact ((Real.sqrt_eq_iff_eq_sq (by positivity) (by positivity)).mpr hsq).symm

/-- The landing written with the Gaussian moment ratio. -/
theorem maxwell_landing_from_moments :
    Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi) * (Real.sqrt 3 / Real.sqrt (8 / Real.pi)) = 1 / 2 := by
  rw [gauss_rms_over_mean]
  exact maxwell_landing

#print axioms thermal_form_not_half
#print axioms maxwell_landing
#print axioms target_N_sq
#print axioms target_N_alt
#print axioms target_N_relation
#print axioms no_rational_count
#print axioms gauss_radial_moment_one
#print axioms gauss_radial_moment_two
#print axioms gauss_mean_abs
#print axioms gauss_mean_sq
#print axioms gauss_rms_over_mean
#print axioms maxwell_landing_from_moments
