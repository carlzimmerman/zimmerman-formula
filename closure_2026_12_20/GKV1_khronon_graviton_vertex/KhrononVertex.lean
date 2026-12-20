/-
GKV1 Lean certificate (charter FROZEN_CRITERIA.md, addendum A1 s8). Physics premises are explicit hypotheses;
no axiom declarations.
(a) band symmetry, (b) band chaining, (c) rotated transversality, (d) rate bound.
-/
import Mathlib

namespace GKV1

open Matrix

/-- (a) For r > 0: r ∈ [1/3, 3] iff 1/r ∈ [1/3, 3]. -/
theorem band_symm (r : ℝ) (hr : 0 < r) :
    (1/3 ≤ r ∧ r ≤ 3) ↔ (1/3 ≤ 1/r ∧ 1/r ≤ 3) := by
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨?_, ?_⟩
    · rw [div_le_div_iff₀ (by norm_num) hr]; linarith
    · rw [div_le_iff₀ hr]; linarith
  · rintro ⟨h1, h2⟩
    rw [div_le_div_iff₀ (by norm_num) hr] at h1
    rw [div_le_iff₀ hr] at h2
    constructor <;> linarith

/-- (b) Band chaining: r₁ ∈ [1/a, a], r₂ ∈ [1/b, b], a, b ≥ 1 give r₁ r₂ ∈ [1/(ab), ab]. -/
theorem band_chain (r₁ r₂ a b : ℝ) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (h1l : 1/a ≤ r₁) (h1u : r₁ ≤ a) (h2l : 1/b ≤ r₂) (h2u : r₂ ≤ b) :
    1/(a*b) ≤ r₁ * r₂ ∧ r₁ * r₂ ≤ a * b := by
  have ha0 : 0 < a := by linarith
  have hb0 : 0 < b := by linarith
  have p1 : 0 < 1/a := by positivity
  have p2 : 0 < 1/b := by positivity
  constructor
  · have : 1/(a*b) = (1/a) * (1/b) := by field_simp
    rw [this]
    exact mul_le_mul h1l h2l p2.le (le_trans p1.le h1l)
  · exact mul_le_mul h1u h2u (le_trans p2.le h2l) ha0.le

/-- (c) Rotated transversality: for Rᵀ R = 1 and ε n = 0, (R ε Rᵀ)(R n) = 0. -/
theorem rotated_transverse (R ε : Matrix (Fin 3) (Fin 3) ℝ) (n : Fin 3 → ℝ)
    (hR : Rᵀ * R = 1) (hε : ε *ᵥ n = 0) :
    (R * ε * Rᵀ) *ᵥ (R *ᵥ n) = 0 := by
  rw [Matrix.mulVec_mulVec, Matrix.mul_assoc, Matrix.mul_assoc, hR, Matrix.mul_one,
    ← Matrix.mulVec_mulVec, hε, Matrix.mulVec_zero]

/-- (d) Rate bound: Γ ≤ G V² P, |V| ≤ B, G, P ≥ 0 give Γ ≤ G B² P; and G B² P < ε ω with ω > 0 gives Γ/ω < ε. -/
theorem rate_bound (Γ G V B P ε ω : ℝ) (hG : 0 ≤ G) (hP : 0 ≤ P) (hV : |V| ≤ B)
    (hΓ : Γ ≤ G * V^2 * P) (hω : 0 < ω) (hs : G * B^2 * P < ε * ω) :
    Γ ≤ G * B^2 * P ∧ Γ / ω < ε := by
  have hV2 : V^2 ≤ B^2 := by
    have h0 : 0 ≤ |V| := abs_nonneg V
    have : |V|^2 ≤ B^2 := pow_le_pow_left₀ h0 hV 2
    simpa [sq_abs] using this
  have h1 : Γ ≤ G * B^2 * P := by
    have : G * V^2 * P ≤ G * B^2 * P := by
      apply mul_le_mul_of_nonneg_right _ hP
      exact mul_le_mul_of_nonneg_left hV2 hG
    linarith
  refine ⟨h1, ?_⟩
  rw [div_lt_iff₀ hω]
  linarith

end GKV1
