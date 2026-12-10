import DRV1.PNDerive

/-!
# DRV1.Scalar — the Minkowski scalar sector of the khronon (addendum A2, item (vi), S14b)

Lane DRV1, addendum A2 (criteria FROZEN_CRITERIA_A2.md, origin fedeb9a3b6). KM1's linear system (Fourier space,
x 16 pi G, lambda = 1 + eps, alpha = r eps) in the variables (phi, s, psi):
* `km1_symmetric`: its coefficient matrix M(omega, k) is symmetric, so the system is the Euler-Lagrange system of the
  quadratic Lagrangian (1/2) v^T M v - 16 pi G rho (phi + psi)-type sources (`quad_EL`: the gradient of
  (1/2) v^T M v is M v for a symmetric M).
* `reduced_scalar`: eliminating the two constraints (phi: no omega^2 term; s: no omega^2 term) leaves, for psi,
  the reduced Lagrangian coefficient A omega^2 - B k^2 with A = (8 + 12 eps)/eps and B = 4 (2 - alpha)/alpha.
* `scalar_healthy`: for eps > 0 and 0 < alpha < 2: A > 0 (no ghost), B > 0 (no gradient instability) and
  c_s^2 = B/A = eps (2 - alpha)/(alpha (2 + 3 eps)) > 0; `dispersion_is_det`: A omega^2 - B k^2 = 0 iff KM1's
  determinant Delta = eps k^2 r + 3 eps omega^2 r - 2 k^2 + 2 omega^2 r vanishes (the same mode).
* `ghost_if_eps_neg`: for -2/3 < eps < 0 the kinetic coefficient is negative (a ghost): the sign condition is real.
RESIDUAL: the quadratic action's derivation from the covariant khronometric action (KM1's sympy expansion); the
overall sign of the quadratic form is fixed by the matter coupling -rho Phi (the record's convention).
-/

namespace DRV1

/-- KM1's coefficient matrix in (phi, s, psi): rows are the H, M, T equations (s rescaled by k: s_k = k s). -/
def km1M (eps k om r : ℝ) : Fin 3 → Fin 3 → ℝ
  | 0, 0 => 2 * r * eps * k ^ 2
  | 0, 1 => 0
  | 0, 2 => -4 * k ^ 2
  | 1, 0 => 0
  | 1, 1 => -2 * eps * k ^ 2
  | 1, 2 => om * k * (-4 - 6 * eps)
  | 2, 0 => -4 * k ^ 2
  | 2, 1 => om * k * (-4 - 6 * eps)
  | 2, 2 => 4 * k ^ 2 + 6 * om ^ 2 - 18 * (1 + eps) * om ^ 2

/-- KM1's H equation without source. -/
def eqHsrc (eps k r phi psi : ℝ) : ℝ := 2 * (r * eps) * k ^ 2 * phi - 4 * k ^ 2 * psi

/-- KM1's momentum equation without source. -/
def eqMsrc (eps k om s psi : ℝ) : ℝ :=
  -2 * (1 + eps) * (k ^ 4 * s + 3 * om * k ^ 2 * psi) + 2 * k ^ 4 * s + 2 * om * k ^ 2 * psi

/-- KM1's trace equation. -/
def eqTsrc (eps k om phi s psi : ℝ) : ℝ :=
  6 * (1 + eps) * (-3 * om ^ 2 * psi - om * k ^ 2 * s) - 4 * k ^ 2 * phi + 4 * k ^ 2 * psi + 6 * om ^ 2 * psi
    + 2 * om * k ^ 2 * s

/-- The matrix reproduces KM1's equations (sources removed; s_k = k s): H, M / k, T. -/
theorem km1_rows (eps k om r phi s psi : ℝ) :
    eqHsrc eps k r phi psi = km1M eps k om r 0 0 * phi + km1M eps k om r 0 1 * (k * s)
        + km1M eps k om r 0 2 * psi ∧
    eqMsrc eps k om s psi = k * (km1M eps k om r 1 0 * phi + km1M eps k om r 1 1 * (k * s)
        + km1M eps k om r 1 2 * psi) ∧
    eqTsrc eps k om phi s psi = km1M eps k om r 2 0 * phi + km1M eps k om r 2 1 * (k * s)
        + km1M eps k om r 2 2 * psi := by
  simp only [eqHsrc, eqMsrc, eqTsrc, km1M]; refine ⟨by ring, by ring, by ring⟩

/-- The matrix is symmetric. -/
theorem km1_symmetric (eps k om r : ℝ) (i j : Fin 3) : km1M eps k om r i j = km1M eps k om r j i := by
  fin_cases i <;> fin_cases j <;> rfl

/-- For a symmetric M the gradient of (1/2) v^T M v in v_i is (M v)_i: the system is Euler-Lagrange. -/
theorem quad_EL (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ i j, M i j = M j i) (v : Fin 3 → ℝ) (i : Fin 3) :
    HasDerivAt (fun t => (1 / 2) * ∑ a : Fin 3, ∑ b : Fin 3,
        M a b * (v a + if a = i then t else 0) * (v b + if b = i then t else 0))
      (∑ b : Fin 3, M i b * v b) 0 := by
  have key : ∀ t, (1 / 2) * ∑ a : Fin 3, ∑ b : Fin 3,
        M a b * (v a + if a = i then t else 0) * (v b + if b = i then t else 0)
      = (1 / 2) * (∑ a : Fin 3, ∑ b : Fin 3, M a b * v a * v b) + t * (∑ b : Fin 3, M i b * v b)
        + t ^ 2 * (M i i / 2) := by
    intro t
    have h10 := hM 1 0; have h20 := hM 2 0; have h21 := hM 2 1
    fin_cases i <;> simp [Fin.sum_univ_three] <;> simp only [h10, h20, h21] <;> ring
  simp only [key]
  have h2 := (((hasDerivAt_const (0 : ℝ) ((1 / 2) * (∑ a : Fin 3, ∑ b : Fin 3, M a b * v a * v b))).add
    ((hasDerivAt_id' (0 : ℝ)).mul_const (∑ b : Fin 3, M i b * v b))).add
    ((hasDerivAt_pow 2 (0 : ℝ)).mul_const (M i i / 2)))
  refine h2.congr_deriv ?_
  simp

/-- Constraint elimination: psi's reduced coefficient M22 - M02^2/M00 - M12^2/M11 equals A omega^2 - B k^2 times k^0
(k != 0, eps != 0, alpha = r eps != 0). -/
theorem reduced_scalar (eps k om r : ℝ) (hk : k ≠ 0) (he : eps ≠ 0) (hr : r ≠ 0) :
    km1M eps k om r 2 2 - km1M eps k om r 0 2 ^ 2 / km1M eps k om r 0 0 - km1M eps k om r 1 2 ^ 2 / km1M eps k om r 1 1
      = (8 + 12 * eps) / eps * om ^ 2 - 4 * (2 - r * eps) / (r * eps) * k ^ 2 := by
  simp only [km1M]
  field_simp
  ring

/-- No ghost, no gradient instability, positive c_s^2, for eps > 0 and 0 < alpha < 2. -/
theorem scalar_healthy (eps alpha : ℝ) (he : 0 < eps) (ha : 0 < alpha) (ha2 : alpha < 2) :
    0 < (8 + 12 * eps) / eps ∧ 0 < 4 * (2 - alpha) / alpha ∧
    (4 * (2 - alpha) / alpha) / ((8 + 12 * eps) / eps) = eps * (2 - alpha) / (alpha * (2 + 3 * eps)) ∧
    0 < eps * (2 - alpha) / (alpha * (2 + 3 * eps)) := by
  refine ⟨by positivity, div_pos (by linarith) ha, ?_, ?_⟩
  · have : (2 : ℝ) + 3 * eps ≠ 0 := by positivity
    field_simp; ring
  · apply div_pos (mul_pos he (by linarith)) (by positivity)

/-- The reduced mode is KM1's determinant mode: A omega^2 - B k^2 = 0 iff Delta = 0 (alpha = r eps). -/
theorem dispersion_is_det (eps k om r : ℝ) (he : eps ≠ 0) (hr : r ≠ 0) :
    ((8 + 12 * eps) / eps * om ^ 2 - 4 * (2 - r * eps) / (r * eps) * k ^ 2 = 0) ↔
      (eps * k ^ 2 * r + 3 * eps * om ^ 2 * r - 2 * k ^ 2 + 2 * om ^ 2 * r = 0) := by
  have e : (8 + 12 * eps) / eps * om ^ 2 - 4 * (2 - r * eps) / (r * eps) * k ^ 2
      = 4 / (r * eps) * (eps * k ^ 2 * r + 3 * eps * om ^ 2 * r - 2 * k ^ 2 + 2 * om ^ 2 * r) := by
    field_simp; ring
  rw [e]
  have : 4 / (r * eps) ≠ 0 := by positivity
  constructor
  · intro h; exact (mul_eq_zero.mp h).resolve_left this
  · intro h; rw [h, mul_zero]

/-- Control: for -2/3 < eps < 0 the kinetic coefficient is negative (a ghost). -/
theorem ghost_if_eps_neg (eps : ℝ) (h1 : -2 / 3 < eps) (h2 : eps < 0) : (8 + 12 * eps) / eps < 0 :=
  div_neg_of_pos_of_neg (by linarith) h2

end DRV1
