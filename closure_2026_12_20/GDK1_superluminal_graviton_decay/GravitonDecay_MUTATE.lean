/-
GDK1 false twin: three false claims; each must fail to build (exactly three errors).
F1 (c) at v = 1: luminal collinear emission is allowed, so q = 0 is not forced.
F2 (a) strict with both speeds equal to 1: collinear momenta give equality, not strict inequality.
F3 (d) with eps / v in place of eps v.
-/
import Mathlib

namespace GDK1_MUTATE

theorem F1_luminal_no_emission (k q : ℝ) (h : 1 * |k| = 1 * |k - q| + |q|) : q = 0 := by
  nlinarith [abs_nonneg q, abs_nonneg (k - q), abs_nonneg k]

theorem F2_strict_at_c (k₁ k₂ : ℝ) (hk : k₁ ≠ 0) : |k₁ + k₂| < 1 * |k₁| + 1 * |k₂| := by
  have t := abs_add_le k₁ k₂
  have p : 0 < |k₁| := abs_pos.mpr hk
  linarith

theorem F3_rate_bound (A k v ε : ℝ) (hk : 0 < k) (hv : 0 < v) :
    A * k ^ 3 / (v * k) < ε ↔ A * k ^ 2 < ε / v := by
  have e : A * k ^ 3 / (v * k) = A * k ^ 2 / v := by field_simp
  rw [e, div_lt_iff₀ hv]

end GDK1_MUTATE
