/-
GDK1 certificate: kinematics of graviton emission and decay for modes with linear dispersion.
Physics premises appear as explicit hypotheses; no axiom declarations.
(a) no graviton decay into two modes at or above c: |k1 + k2| <= v1 |k1| + v2 |k2| for v1, v2 >= 1,
    strictly if v1 > 1 and k1 /= 0;
(b) an open channel: for v > 1 there is q /= 0 in the plane with v |k| = v |k - q| + |q| (k = (1, 0), |q| = 1);
(c) a subluminal quantum (0 <= v < 1) cannot emit: v |k| = v |k - q| + |q| forces q = 0;
(d) rate bound: for k, v > 0, A k^3 / (v k) < eps iff A k^2 < eps v.
-/
import Mathlib

namespace GDK1

theorem no_graviton_decay {E : Type*} [NormedAddCommGroup E] (k₁ k₂ : E) (v₁ v₂ : ℝ)
    (h₁ : 1 ≤ v₁) (h₂ : 1 ≤ v₂) : ‖k₁ + k₂‖ ≤ v₁ * ‖k₁‖ + v₂ * ‖k₂‖ := by
  have t := norm_add_le k₁ k₂
  have a₁ : ‖k₁‖ ≤ v₁ * ‖k₁‖ := by nlinarith [norm_nonneg k₁]
  have a₂ : ‖k₂‖ ≤ v₂ * ‖k₂‖ := by nlinarith [norm_nonneg k₂]
  linarith

theorem no_graviton_decay_strict {E : Type*} [NormedAddCommGroup E] (k₁ k₂ : E) (v₁ v₂ : ℝ)
    (h₁ : 1 < v₁) (h₂ : 1 ≤ v₂) (hk : k₁ ≠ 0) : ‖k₁ + k₂‖ < v₁ * ‖k₁‖ + v₂ * ‖k₂‖ := by
  have t := norm_add_le k₁ k₂
  have p : 0 < ‖k₁‖ := norm_pos_iff.mpr hk
  have a₁ : ‖k₁‖ < v₁ * ‖k₁‖ := by nlinarith
  have a₂ : ‖k₂‖ ≤ v₂ * ‖k₂‖ := by nlinarith [norm_nonneg k₂]
  linarith

theorem open_channel (v : ℝ) (hv : 1 < v) :
    ∃ x y : ℝ, (x ≠ 0 ∨ y ≠ 0) ∧
      v * 1 = v * Real.sqrt ((1 - x) ^ 2 + y ^ 2) + Real.sqrt (x ^ 2 + y ^ 2) := by
  have hvpos : 0 < v := by linarith
  have ha0 : 0 < 1 / v := by positivity
  have ha1 : 1 / v < 1 := by rw [div_lt_one hvpos]; exact hv
  have hav : v * (1 / v) = 1 := by field_simp
  have hx0 : 0 < 1 / v + (1 - (1 / v) ^ 2) / 2 := by nlinarith
  have hx1 : 1 / v + (1 - (1 / v) ^ 2) / 2 ≤ 1 := by nlinarith [sq_nonneg (1 - 1 / v)]
  refine ⟨1 / v + (1 - (1 / v) ^ 2) / 2, Real.sqrt (1 - (1 / v + (1 - (1 / v) ^ 2) / 2) ^ 2),
    Or.inl hx0.ne', ?_⟩
  have hy : Real.sqrt (1 - (1 / v + (1 - (1 / v) ^ 2) / 2) ^ 2) ^ 2
      = 1 - (1 / v + (1 - (1 / v) ^ 2) / 2) ^ 2 := Real.sq_sqrt (by nlinarith)
  have e1 : (1 / v + (1 - (1 / v) ^ 2) / 2) ^ 2
      + Real.sqrt (1 - (1 / v + (1 - (1 / v) ^ 2) / 2) ^ 2) ^ 2 = 1 := by rw [hy]; ring
  have e2 : (1 - (1 / v + (1 - (1 / v) ^ 2) / 2)) ^ 2
      + Real.sqrt (1 - (1 / v + (1 - (1 / v) ^ 2) / 2) ^ 2) ^ 2 = (1 - 1 / v) ^ 2 := by
    rw [hy]; ring
  rw [e1, e2, Real.sqrt_one, Real.sqrt_sq (by linarith)]
  nlinarith [hav]

theorem subluminal_no_emission {E : Type*} [NormedAddCommGroup E] (k q : E) (v : ℝ)
    (h0 : 0 ≤ v) (h1 : v < 1) (h : v * ‖k‖ = v * ‖k - q‖ + ‖q‖) : q = 0 := by
  have tri : ‖k‖ ≤ ‖k - q‖ + ‖q‖ := by
    calc ‖k‖ = ‖(k - q) + q‖ := by rw [sub_add_cancel]
      _ ≤ ‖k - q‖ + ‖q‖ := norm_add_le _ _
  have m := mul_le_mul_of_nonneg_left tri h0
  have hq : ‖q‖ = 0 := by nlinarith [norm_nonneg q]
  exact norm_eq_zero.mp hq

theorem rate_bound (A k v ε : ℝ) (hk : 0 < k) (hv : 0 < v) :
    A * k ^ 3 / (v * k) < ε ↔ A * k ^ 2 < ε * v := by
  have e : A * k ^ 3 / (v * k) = A * k ^ 2 / v := by field_simp
  rw [e, div_lt_iff₀ hv]

end GDK1
