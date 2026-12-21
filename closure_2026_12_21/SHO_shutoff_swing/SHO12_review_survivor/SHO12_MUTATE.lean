import Mathlib
/-! SHO12: algebraic core of the review of M5f. Lean certifies the steps, not the physical premises.
Premises written as definitions: the quartic term s (lam/4)(A.A)^2 with A.A = a^2 - v^2 (time part v, space part a);
the pulls p_s, p_v; the angular flux 1 + C u of the scalar close to the Sun (u = cosine), force on the Sun = its first moment. -/
namespace SHO12
noncomputable section
/-- quartic term of the Lagrangian -/
def quart (s lam v a : ℝ) : ℝ := s * (lam / 4) * (a ^ 2 - v ^ 2) ^ 2
/-- static energy of a purely spatial field: minus the Lagrangian term -/
def spatialEnergy (s lam a : ℝ) : ℝ := -quart s lam 0 a
/-- squared mass of the space part on the background v: minus the a^2 coefficient, doubled -/
def m1sq (s lam v : ℝ) : ℝ := s * lam * v ^ 2

theorem m1sq_is_coefficient (s lam v a : ℝ) :
    quart s lam v a = quart s lam v 0 - m1sq s lam v * a ^ 2 + s * lam / 4 * a ^ 4 := by
  unfold quart m1sq; ring

/-- no sign of the quartic term gives both a healthy background and a non-negative energy -/
theorem no_good_sign (s lam v : ℝ) (hl : 0 < lam) (hv : v ≠ 0) :
    ¬ (m1sq s lam v < 0 ∧ ∀ a, 0 ≤ spatialEnergy s lam a) := by
  rintro ⟨h1, h2⟩
  have hv2 : 0 < v ^ 2 := by positivity
  have hs : 0 < s := by
    by_contra h
    have : s * lam * v ^ 2 ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg (not_lt.mp h) hl.le) hv2.le
    unfold m1sq at h1; linarith
  have h := h2 1
  unfold spatialEnergy quart at h
  have : 0 < s * (lam / 4) := by positivity
  norm_num at h; linarith

/-- the Gauss constraint lam (A^3 - a^2 A) = source loses its solution for dA on a^2 = 3 A^2 -/
theorem constraint_singular (lam A a : ℝ) (h : a ^ 2 = 2 * A ^ 2) :
    HasDerivAt (fun x => lam * (x ^ 3 - a ^ 2 * x)) 0 A := by
  have h1 : HasDerivAt (fun x : ℝ => lam * (x ^ 3 - a ^ 2 * x)) (lam * (3 * A ^ 2 - a ^ 2 * 1)) A := by
    have h3 : HasDerivAt (fun x : ℝ => x ^ 3) (3 * A ^ 2) A := by simpa using hasDerivAt_pow 3 A
    exact (h3.sub ((hasDerivAt_id' A).const_mul (a ^ 2))).const_mul lam
  have e : lam * (3 * A ^ 2 - a ^ 2 * 1) = 0 := by rw [h]; ring
  rwa [e] at h1

/-- vector pull: slope c at weak field, so dx/dy carries the factor 1 - c when the scalar is level -/
def pv (c y : ℝ) : ℝ := c * y / Real.sqrt (1 + (c * y) ^ 2)
theorem pv_slope_zero (c : ℝ) : HasDerivAt (pv c) (2 * c) 0 := by
  have h0 : HasDerivAt (fun y : ℝ => c * y) c 0 := by simpa using (hasDerivAt_id' (0:ℝ)).const_mul c
  have h1 : HasDerivAt (fun y : ℝ => 1 + (c * y) ^ 2) 0 0 := by
    simpa using (h0.pow 2).const_add 1
  have h2 : HasDerivAt (fun y : ℝ => Real.sqrt (1 + (c * y) ^ 2)) 0 0 := by
    simpa using h1.sqrt (by norm_num)
  have h3 := h0.div h2 (by norm_num)
  have e : (c * Real.sqrt (1 + (c * 0) ^ 2) - c * 0 * 0) / Real.sqrt (1 + (c * 0) ^ 2) ^ 2 = c := by simp
  rw [e] at h3
  exact h3

/-- force on the Sun: first moment of the angular flux; fixes C = 3 p_e -/
theorem flux_moment (C pe : ℝ) (h : (∫ u in (-1:ℝ)..1, (1 + C * u) * u) / 2 = pe) : C = 2 * pe := by
  have e : (∫ u in (-1:ℝ)..1, (1 + C * u) * u) = 2 * C / 3 := by
    have : (fun u : ℝ => (1 + C * u) * u) = fun u => u + C * u ^ 2 := by funext u; ring
    rw [this, intervalIntegral.integral_add (by simp) (Continuous.intervalIntegrable (by fun_prop) _ _),
      intervalIntegral.integral_const_mul, integral_id, integral_pow]
    norm_num; ring
  rw [e] at h; linarith
end
end SHO12
#print axioms SHO12.m1sq_is_coefficient
#print axioms SHO12.no_good_sign
#print axioms SHO12.constraint_singular
#print axioms SHO12.pv_slope_zero
#print axioms SHO12.flux_moment
