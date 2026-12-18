/-
  SCALAR_GRADIENT_KAPPA — K16 covariance-isotropy certificate.

  Lane `deepseek_push/another_kappa_attempt`. Charter FROZEN_CRITERIA_K16.md committed alone
  (7bf6da6e03) before this Lean file / K16 script.

  Physical setup: a single real canonical scalar φ in an isotropic centred Gaussian state.
  At a point A_i = ∂_i φ is a centred Gaussian 3-vector with covariance G_ij = <A_i A_j>.
  Rotational symmetry of the state gives G = λ • 1; hence the three components are
  independent Gaussians and the one-point radial law is chi-3, with M2/M1 = sqrt(3π/8)
  (the latter is already certified in AnotherKappa.gauss_rms_over_mean).

  These three theorems formalize the finite-dimensional covariance step only:
    * cubic_cov_eq_scalar : cubic symmetry (cyclic P3 + reflection R3 + symmetry) forces
      a 3x3 real covariance matrix to be scalar.
    * cubic_cov_offdiag_zero : all off-diagonal entries vanish.
    * cubic_cov_diag_eq : the three diagonal variances are equal.
  The Gaussian moment/measure derivation and the scalar-gradient identification are analytic
  (K16 note), not claimed as a theorem of frozen v3s. No gate word moves.
-/
import Mathlib.Data.Matrix.Basic
import Mathlib.Tactic

open Matrix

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

#print axioms cubic_cov_eq_scalar
#print axioms cubic_cov_offdiag_zero
#print axioms cubic_cov_diag_eq
