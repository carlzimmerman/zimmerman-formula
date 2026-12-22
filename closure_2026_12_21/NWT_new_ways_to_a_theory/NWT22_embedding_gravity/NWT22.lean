import Mathlib

/-!
# NWT22: exact parts of the embedding-gravity lane

Certified: algebra that follows from Gauss's equation and the field equation at a point. The premises (Gauss, tau^mn b_mn = 0, Einstein's
equation with the embedding stress, the dispersion relation of the slow pair) are inputs. Not certified: the dispersion relation itself, the sampled
backgrounds, anything about data. Normals `E` have positive length: one bulk time.
-/

open Finset Real

namespace NWT22

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Exact dust (`b00 = 0`) needs `R_mn u^m u^n <= 0`, here `S`; matter without enough dark energy has `S > 0`. Gauss traced: `b00.B = S + sum |b0i|^2`. -/
theorem dust_needs_repulsion (b00 B : E) (b0 : Fin 3 → E) (S : ℝ)
    (gauss : inner ℝ b00 B = S + ∑ i, ‖b0 i‖ ^ 2) (dust : b00 = 0) : S ≤ 0 := by
  rw [dust, inner_zero_left] at gauss
  have : 0 ≤ ∑ i, ‖b0 i‖ ^ 2 := sum_nonneg fun i _ => sq_nonneg _
  linarith

/-- With attraction (`S > 0`) and positive density the even pressure is a tension. -/
theorem pressure_negative (b00 B : E) (b0 : Fin 3 → E) (S ρ p : ℝ) (hS : 0 < S) (hρ : 0 < ρ)
    (gauss : inner ℝ b00 B = S + ∑ i, ‖b0 i‖ ^ 2) (rt : ρ • b00 + p • B = 0) : p < 0 := by
  have h0 : 0 ≤ ∑ i, ‖b0 i‖ ^ 2 := sum_nonneg fun i _ => sq_nonneg _
  have h1 : inner ℝ b00 (ρ • b00 + p • B) = 0 := by rw [rt, inner_zero_right]
  rw [inner_add_right, inner_smul_right, inner_smul_right, real_inner_self_eq_norm_sq, gauss] at h1
  have hb : b00 ≠ 0 := by
    intro h; rw [h, inner_zero_left] at gauss; linarith
  have h2 : 0 < ρ * ‖b00‖ ^ 2 := by positivity
  by_contra hp
  have h3 : 0 ≤ p * (S + ∑ i, ‖b0 i‖ ^ 2) := mul_nonneg (not_lt.mp hp) (by linarith)
  linarith

/-- The tension has a floor: `|p| |B|^2 >= rho S`. It vanishes only when the surface is bent without limit. -/
theorem pressure_floor (b00 B : E) (b0 : Fin 3 → E) (S ρ p : ℝ) (hS : 0 < S) (hρ : 0 < ρ)
    (gauss : inner ℝ b00 B = S + ∑ i, ‖b0 i‖ ^ 2) (rt : ρ • b00 + p • B = 0) : ρ * S ≤ -p * ‖B‖ ^ 2 := by
  have h0 : 0 ≤ ∑ i, ‖b0 i‖ ^ 2 := sum_nonneg fun i _ => sq_nonneg _
  have h1 : inner ℝ (ρ • b00 + p • B) B = 0 := by rw [rt, inner_zero_left]
  rw [inner_add_left, real_inner_smul_left, real_inner_smul_left, real_inner_self_eq_norm_sq, gauss] at h1
  nlinarith [mul_nonneg hρ.le h0]

/-- The slow pair `(g - β)^2 = ε (g + β)`, `g = (growth rate / wave number)^2`: for `ε > 0` it never has two real roots `g <= 0`,
which is what waves without growth need. -/
theorem slow_pair_unstable (ε β : ℝ) (hε : 0 < ε) :
    ¬ ∃ g₁ g₂ : ℝ, g₁ ≤ 0 ∧ g₂ ≤ 0 ∧ ∀ g : ℝ, (g - β) ^ 2 - ε * (g + β) = (g - g₁) * (g - g₂) := by
  rintro ⟨g₁, g₂, h1, h2, h⟩
  have a := h 0
  have b := h 1
  have hs : g₁ + g₂ = 2 * β + ε := by linarith
  have hp : g₁ * g₂ = β ^ 2 - ε * β := by linarith
  nlinarith [sq_nonneg (g₁ - g₂)]

/-- For a tension (`β > 0`) there is a growing real solution, faster than `β`. -/
theorem slow_pair_grows (ε β : ℝ) (hε : 0 < ε) (hβ : 0 < β) : ∃ g, β < g ∧ (g - β) ^ 2 = ε * (g + β) := by
  have hd : 0 < ε ^ 2 + 8 * ε * β := by positivity
  refine ⟨(2 * β + ε + √(ε ^ 2 + 8 * ε * β)) / 2, ?_, ?_⟩
  · have := Real.sqrt_pos.mpr hd; linarith
  · have := Real.sq_sqrt hd.le; nlinarith

/-- Six time-like normals. `c a` weights of the crumple's directions, `s a = |σ(nn,nn)|`, `d a = |σ(nn,δ)|`. The two traces are identities of an
inverse matrix in six dimensions. No growth in every direction needs `3 ρe s <= ρt d`; then the embedding part is at most a sixth. -/
theorem share_at_most_sixth {n : ℕ} (c s d : Fin n → ℝ) (ρt ρe : ℝ) (hc : ∀ a, 0 ≤ c a)
    (tr6 : ∑ a, c a * s a = 6) (tr3 : ∑ a, c a * d a = 3) (st : ∀ a, 3 * ρe * s a ≤ ρt * d a) : 6 * ρe ≤ ρt := by
  have h : ∑ a, 3 * ρe * (c a * s a) ≤ ∑ a, ρt * (c a * d a) :=
    sum_le_sum fun a _ => by nlinarith [mul_le_mul_of_nonneg_left (st a) (hc a)]
  rw [← mul_sum, ← mul_sum, tr6, tr3] at h
  linarith

/-- The needed share 5.41/6.41 is above a sixth. -/
theorem share_needed : (1 : ℝ) / 6 < 5.41 / 6.41 := by norm_num

/-- The symmetric surface: `a^4 r √(R) = C` with total `R = a^(-3)` gives `r = C a^(-5/2)`, not `a^(-3)` (written with `x = √a`). -/
theorem symmetric_not_dust (x r C : ℝ) (hx : 0 < x) (h : x ^ 8 * r * (1 / x ^ 3) = C) : r * x ^ 5 = C := by
  rw [← h]; field_simp

end NWT22

#print axioms NWT22.dust_needs_repulsion
#print axioms NWT22.pressure_negative
#print axioms NWT22.pressure_floor
#print axioms NWT22.slow_pair_unstable
#print axioms NWT22.slow_pair_grows
#print axioms NWT22.share_at_most_sixth
#print axioms NWT22.share_needed
#print axioms NWT22.symmetric_not_dust
