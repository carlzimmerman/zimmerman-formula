/-
  SCALAR_GRADIENT_KAPPA — K16 covariance-isotropy certificate.

  Lane `deepseek_push/another_kappa_attempt`. Charter FROZEN_CRITERIA_K16.md committed alone
  (7bf6da6e03) before this Lean file / K16 script.

  Physical setup: a single real canonical scalar φ in an isotropic centred Gaussian state.
  At a point A_i = ∂_i φ is a centred Gaussian 3-vector with covariance G_ij = <A_i A_j>.
  Rotational symmetry of the state gives G = λ • 1; hence the three components are
  independent Gaussians and the one-point radial law is chi-3, with M2/M1 = sqrt(3π/8)
  (the latter is already certified in AnotherKappa.gauss_rms_over_mean).

  The first three theorems formalize the finite-dimensional covariance step; the remaining six
  prove the scaled chi-3 moment integrals, M1/M2 formulas, the ratio sqrt(3π/8), and the
  landing with kappa_PT:
    * cubic_cov_eq_scalar : cubic symmetry (cyclic P3 + reflection R3 + symmetry) forces
      a 3x3 real covariance matrix to be scalar.
    * cubic_cov_offdiag_zero : all off-diagonal entries vanish.
    * cubic_cov_diag_eq : the three diagonal variances are equal.
  The Gaussian moment/measure derivation and the scalar-gradient identification are analytic
  (K16 note), not claimed as a theorem of frozen v3s. No gate word moves.
-/
import AnotherKappa
import Mathlib.Data.Matrix.Basic
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.Tactic

open Matrix MeasureTheory Set Real

/-- Cyclic permutation of the three Cartesian axes. -/
def P3 : Matrix (Fin 3) (Fin 3) ℝ := !![0, 1, 0; 0, 0, 1; 1, 0, 0]

/-- Reflection flipping the second Cartesian axis. -/
def R3 : Matrix (Fin 3) (Fin 3) ℝ := !![1, 0, 0; 0, -1, 0; 0, 0, 1]

/-- Cubic covariance theorem: a symmetric 3x3 covariance invariant under the cyclic
permutation `P3` and the reflection `R3` is a scalar multiple of the identity. -/
theorem cubic_cov_eq_scalar (C : Matrix (Fin 3) (Fin 3) ℝ)
    (hcyc : P3 * C * P3ᵀ = C) (href : R3 * C * R3ᵀ = C)
    (hsym : ∀ i j, C i j = C j i) :
    ∃ lam : ℝ, C = lam • (1 : Matrix (Fin 3) (Fin 3) ℝ) := by
  have entry : ∀ (M : Matrix (Fin 3) (Fin 3) ℝ) i j,
      (P3 * M * P3ᵀ) i j = M (i + 1) (j + 1) := by
    intro M i j
    fin_cases i <;> fin_cases j <;>
      simp only [P3, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three] <;> simp
  have rentry : ∀ (M : Matrix (Fin 3) (Fin 3) ℝ) i j,
      (R3 * M * R3ᵀ) i j =
        M i j * (if i = 1 then -1 else 1) * (if j = 1 then -1 else 1) := by
    intro M i j
    fin_cases i <;> fin_cases j <;>
      simp only [R3, Matrix.mul_apply, Matrix.transpose_apply, Fin.sum_univ_three] <;> simp
  have hc : ∀ i j : Fin 3, C (i + 1) (j + 1) = C i j := by
    intro i j
    rw [← entry C i j]
    exact congr_fun (congr_fun hcyc i) j
  have hr : ∀ i j : Fin 3,
      C i j * (if i = 1 then -1 else 1) * (if j = 1 then -1 else 1) = C i j := by
    intro i j
    rw [← rentry C i j]
    exact congr_fun (congr_fun href i) j
  refine ⟨C 0 0, ?_⟩
  ext i j
  fin_cases i <;> fin_cases j <;> simp
  all_goals
    try have := hc 0 0
    try have := hc 1 1
    try have := hc 0 1
    try have := hc 0 2
    try have := hc 1 0
    try have := hc 2 0
    try have := hr 0 0
    try have := hr 0 1
    try have := hr 1 0
    try have := hr 1 1
    try have := hsym 0 1
    try have := hsym 0 2
    try have := hsym 1 2
    simp at * <;> nlinarith

/-- Off-diagonal covariance entries vanish under cubic symmetry. -/
theorem cubic_cov_offdiag_zero (C : Matrix (Fin 3) (Fin 3) ℝ)
    (hcyc : P3 * C * P3ᵀ = C) (href : R3 * C * R3ᵀ = C)
    (hsym : ∀ i j, C i j = C j i) :
    C 0 1 = 0 ∧ C 0 2 = 0 ∧ C 1 2 = 0 := by
  rcases cubic_cov_eq_scalar C hcyc href hsym with ⟨lam, hC⟩
  rw [hC]
  simp [Matrix.smul_apply]

/-- The three diagonal variances are equal under cubic symmetry. -/
theorem cubic_cov_diag_eq (C : Matrix (Fin 3) (Fin 3) ℝ)
    (hcyc : P3 * C * P3ᵀ = C) (href : R3 * C * R3ᵀ = C)
    (hsym : ∀ i j, C i j = C j i) :
    C 0 0 = C 1 1 ∧ C 1 1 = C 2 2 := by
  rcases cubic_cov_eq_scalar C hcyc href hsym with ⟨lam, hC⟩
  rw [hC]
  simp [Matrix.smul_apply]

/-- Scaled radial integral for the 3D Gaussian: ∫_0^∞ x^3 e^{-x^2/(2σ^2)} dx = 2 σ^4. -/
theorem gauss_radial_moment_one_scaled (σ : ℝ) (hσ : 0 < σ) :
    ∫ x in Set.Ioi (0 : ℝ), x ^ 3 * Real.exp (-x ^ 2 / (2 * σ ^ 2)) = 2 * σ ^ 4 := by
  have h := integral_comp_mul_left_Ioi (g := fun y : ℝ => y ^ 3 * Real.exp (-y ^ 2 / 2))
    (a := (0 : ℝ)) (b := σ⁻¹) (inv_pos.mpr hσ)
  have h0 : (σ⁻¹) * (0 : ℝ) = 0 := mul_zero _
  rw [h0, inv_inv] at h
  have h2 : (∫ x in Set.Ioi (0 : ℝ), (fun y : ℝ => y ^ 3 * Real.exp (-y ^ 2 / 2)) (σ⁻¹ * x))
      = σ⁻¹ ^ 3 * ∫ x in Set.Ioi (0 : ℝ), x ^ 3 * Real.exp (-x ^ 2 / (2 * σ ^ 2)) := by
    have : (fun x : ℝ => (σ⁻¹ * x) ^ 3 * Real.exp (-(σ⁻¹ * x) ^ 2 / 2))
        = fun x : ℝ => σ⁻¹ ^ 3 * (x ^ 3 * Real.exp (-x ^ 2 / (2 * σ ^ 2))) := by
      funext x
      have hsq : (σ⁻¹ * x) ^ 2 = x ^ 2 / σ ^ 2 := by field_simp [hσ.ne']
      rw [mul_pow, hsq]
      ring
    rw [this, integral_const_mul]
  rw [h2, gauss_radial_moment_one, smul_eq_mul] at h
  have hI : ∫ x in Set.Ioi (0 : ℝ), x ^ 3 * Real.exp (-x ^ 2 / (2 * σ ^ 2)) = σ ^ 3 * (σ * 2) := by
    rw [← h]
    field_simp
  rw [hI]
  ring

/-- Scaled radial integral: ∫_0^∞ x^4 e^{-x^2/(2σ^2)} dx = 3 sqrt(2π) σ^5 / 2. -/
theorem gauss_radial_moment_two_scaled (σ : ℝ) (hσ : 0 < σ) :
    ∫ x in Set.Ioi (0 : ℝ), x ^ 4 * Real.exp (-x ^ 2 / (2 * σ ^ 2))
      = 3 * Real.sqrt (2 * Real.pi) * σ ^ 5 / 2 := by
  have h := integral_comp_mul_left_Ioi (g := fun y : ℝ => y ^ 4 * Real.exp (-y ^ 2 / 2))
    (a := (0 : ℝ)) (b := σ⁻¹) (inv_pos.mpr hσ)
  have h0 : (σ⁻¹) * (0 : ℝ) = 0 := mul_zero _
  rw [h0, inv_inv] at h
  have h2 : (∫ x in Set.Ioi (0 : ℝ), (fun y : ℝ => y ^ 4 * Real.exp (-y ^ 2 / 2)) (σ⁻¹ * x))
      = σ⁻¹ ^ 4 * ∫ x in Set.Ioi (0 : ℝ), x ^ 4 * Real.exp (-x ^ 2 / (2 * σ ^ 2)) := by
    have : (fun x : ℝ => (σ⁻¹ * x) ^ 4 * Real.exp (-(σ⁻¹ * x) ^ 2 / 2))
        = fun x : ℝ => σ⁻¹ ^ 4 * (x ^ 4 * Real.exp (-x ^ 2 / (2 * σ ^ 2))) := by
      funext x
      have hsq : (σ⁻¹ * x) ^ 2 = x ^ 2 / σ ^ 2 := by field_simp [hσ.ne']
      rw [mul_pow, hsq]
      ring
    rw [this, integral_const_mul]
  rw [h2, gauss_radial_moment_two, smul_eq_mul] at h
  have hI : ∫ x in Set.Ioi (0 : ℝ), x ^ 4 * Real.exp (-x ^ 2 / (2 * σ ^ 2))
      = σ ^ 4 * (σ * (3 * Real.sqrt (2 * Real.pi) / 2)) := by
    rw [← h]
    field_simp
  rw [hI]
  ring

/-- Scaled 3D Gaussian mean magnitude: M1 = 2 σ sqrt(2/π). -/
theorem gauss_mean_abs_scaled (σ : ℝ) (hσ : 0 < σ) :
    4 * Real.pi / (2 * Real.pi * σ ^ 2) ^ (3 / 2 : ℝ)
      * (∫ x in Set.Ioi (0 : ℝ), x ^ 3 * Real.exp (-x ^ 2 / (2 * σ ^ 2)))
      = 2 * σ * Real.sqrt (2 / Real.pi) := by
  rw [gauss_radial_moment_one_scaled σ hσ]
  have hpos : (0 : ℝ) < 2 * Real.pi * σ ^ 2 := by positivity
  have hsqrt : (2 * Real.pi * σ ^ 2) ^ (3 / 2 : ℝ)
      = (2 * Real.pi) * Real.sqrt (2 * Real.pi) * σ ^ 3 := by
    rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, Real.rpow_add hpos, Real.rpow_one]
    rw [← Real.sqrt_eq_rpow, show 2 * Real.pi * σ ^ 2 = (2 * Real.pi) * σ ^ 2 by ring,
      Real.sqrt_mul (by positivity : (0 : ℝ) ≤ 2 * Real.pi)]
    rw [Real.sqrt_sq hσ.le]
    ring
  rw [hsqrt]
  have hsq : Real.sqrt (2 / Real.pi) = Real.sqrt (2 * Real.pi) / Real.pi := by
    have h : 2 / Real.pi = (2 * Real.pi) / Real.pi ^ 2 := by field_simp [Real.pi_pos.ne']
    rw [h, Real.sqrt_div (by positivity : (0 : ℝ) ≤ 2 * Real.pi), Real.sqrt_sq Real.pi_pos.le]
  rw [hsq]
  field_simp [Real.pi_pos.ne', (Real.sqrt_pos.mpr (by positivity : (0 : ℝ) < 2 * Real.pi)).ne']
  have hsqp : Real.sqrt (Real.pi * 2) ^ 2 = Real.pi * 2 := Real.sq_sqrt (by positivity)
  nlinarith

/-- Scaled 3D Gaussian mean square: M2^2 = 3 σ^2. -/
theorem gauss_mean_sq_scaled (σ : ℝ) (hσ : 0 < σ) :
    4 * Real.pi / (2 * Real.pi * σ ^ 2) ^ (3 / 2 : ℝ)
      * (∫ x in Set.Ioi (0 : ℝ), x ^ 4 * Real.exp (-x ^ 2 / (2 * σ ^ 2)))
      = 3 * σ ^ 2 := by
  rw [gauss_radial_moment_two_scaled σ hσ]
  have hpos : (0 : ℝ) < 2 * Real.pi * σ ^ 2 := by positivity
  have hsqrt : (2 * Real.pi * σ ^ 2) ^ (3 / 2 : ℝ)
      = (2 * Real.pi) * Real.sqrt (2 * Real.pi) * σ ^ 3 := by
    rw [show (3 / 2 : ℝ) = 1 + 1 / 2 by norm_num, Real.rpow_add hpos, Real.rpow_one]
    rw [← Real.sqrt_eq_rpow, show 2 * Real.pi * σ ^ 2 = (2 * Real.pi) * σ ^ 2 by ring,
      Real.sqrt_mul (by positivity : (0 : ℝ) ≤ 2 * Real.pi)]
    rw [Real.sqrt_sq hσ.le]
    ring
  rw [hsqrt]
  field_simp [Real.pi_pos.ne', hσ.ne',
    (Real.sqrt_pos.mpr (by positivity : (0 : ℝ) < 2 * Real.pi)).ne']
  ring

/-- Scaled chi-3 rms-to-mean ratio: sqrt(3 σ^2)/(2σ sqrt(2/π)) = sqrt(3π/8). -/
theorem gauss_rms_over_mean_scaled (σ : ℝ) (hσ : 0 < σ) :
    (Real.sqrt 3 * σ) / (2 * σ * Real.sqrt (2 / Real.pi)) = Real.sqrt (3 * Real.pi / 8) := by
  have hsq : 3 * Real.pi / 8
      = ((Real.sqrt 3 * σ) / (2 * σ * Real.sqrt (2 / Real.pi))) ^ 2 := by
    rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3),
      Real.sq_sqrt (by positivity : (0 : ℝ) ≤ 2 / Real.pi)]
    field_simp [hσ.ne']
    ring
  exact ((Real.sqrt_eq_iff_eq_sq (by positivity) (by positivity)).mpr hsq).symm

/-- Landing for arbitrary σ: (M2/M1) * kappa_PT = 1/2. -/
theorem scalar_gradient_landing_scaled (σ : ℝ) (hσ : 0 < σ) :
    (Real.sqrt (8 * Real.pi / 3) / (2 * Real.pi))
      * ((Real.sqrt 3 * σ) / (2 * σ * Real.sqrt (2 / Real.pi))) = 1 / 2 := by
  rw [gauss_rms_over_mean_scaled σ hσ]
  exact maxwell_landing

#print axioms cubic_cov_eq_scalar
#print axioms cubic_cov_offdiag_zero
#print axioms cubic_cov_diag_eq
#print axioms gauss_radial_moment_one_scaled
#print axioms gauss_radial_moment_two_scaled
#print axioms gauss_mean_abs_scaled
#print axioms gauss_mean_sq_scaled
#print axioms gauss_rms_over_mean_scaled
#print axioms scalar_gradient_landing_scaled
