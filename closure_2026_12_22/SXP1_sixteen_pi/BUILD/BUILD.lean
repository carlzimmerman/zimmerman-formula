import Mathlib
/-! SXP1 BUILD: algebra of the action with a0 as a field A and a flux. Premises are hypotheses. s is free. -/
namespace SXP1B
open Real

/-- A-derivative of the law with rest energy, at fixed polarization k = K|P|. -/
theorem law_A_deriv (A k K s : ℝ) (hA : 0 < A) (hk : k < A) :
    HasDerivAt (fun a => a^2/K * ((-(k/a) - Real.log (1 - k/a)) + s))
      (A/K * (2*s + 2*(-(k/A) - Real.log (1 - k/A)) - (k/A)*((k/A)/(1 - k/A)))) A := by
  have hA' : A ≠ 0 := hA.ne'
  have hx : 0 < 1 - k/A := by rw [sub_pos, div_lt_one hA]; exact hk
  have h1 : HasDerivAt (fun a : ℝ => k/a) (-(k/A^2)) A := by
    have := (hasDerivAt_inv hA').const_mul k
    simpa [div_eq_mul_inv, mul_comm] using this
  have h2 : HasDerivAt (fun a : ℝ => Real.log (1 - k/a)) ((-(-(k/A^2)))/(1 - k/A)) A :=
    (h1.const_sub 1).log hx.ne'
  have h3 : HasDerivAt (fun a : ℝ => a^2/K) (2*A/K) A := by
    simpa using (hasDerivAt_pow 2 A).div_const K
  have h4 := h3.mul (((h1.neg).sub h2).add_const s)
  refine h4.congr_deriv ?_
  have e : k/A^2 = (k/A)/A := by field_simp
  simp only [Pi.sub_apply, Pi.neg_apply]
  rw [e]
  generalize k/A = x at hx ⊢
  have hx' : 1 - x ≠ 0 := hx.ne'
  generalize Real.log (1 - x) = L
  by_cases hK : K = 0
  · simp [hK]
  · field_simp
    ring

/-- A field with no gradient is constant, whatever matter or polarization do. -/
theorem A_const (A : (Fin 4 → ℝ) → ℝ) (hd : Differentiable ℝ A)
    (h : ∀ z, fderiv ℝ A z = 0) (z z' : Fin 4 → ℝ) : A z = A z' :=
  is_const_of_fderiv_eq_zero hd h z z'

/-- With open time the A equation always has a flux. -/
theorem flux_exists (σ : ℝ → ℝ) (hσ : Continuous σ) : ∃ F : ℝ → ℝ, ∀ t, HasDerivAt F (σ t) t :=
  ⟨fun t => ∫ u in (0:ℝ)..t, σ u, fun t => hσ.integral_hasStrictDerivAt 0 t |>.hasDerivAt⟩

/-- With closed time and a single valued flux, a constant positive rate is impossible. -/
theorem closed_time_obstruction (F : ℝ → ℝ) (c T : ℝ) (hT : 0 < T)
    (hF : ∀ t, HasDerivAt F c t) (hp : F T = F 0) : c = 0 := by
  have h := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := T) (f := F) (f' := fun _ => c)
    (fun t _ => hF t) intervalIntegrable_const
  rw [hp, sub_self, intervalIntegral.integral_const] at h
  simp at h
  rcases h with h | h
  · exact absurd h hT.ne'
  · exact h

/-- Weights: rest energy goes as t^2, a coefficient Lambda as t^4; equal only for t = 1. -/
theorem weight_rest (A K s V t : ℝ) (ht : t ≠ 0) :
    (t^4*V) * ((A/t)^2/K*s) = t^2 * (V * (A^2/K*s)) := by field_simp

theorem lambda_forbidden (Lam V : ℝ) (hV : V ≠ 0)
    (h : ∀ t : ℝ, 0 < t → (t^4*V)*Lam = t^2*(V*Lam)) : Lam = 0 := by
  have := h 2 (by norm_num)
  have h2 : V*Lam = 0 := by linarith
  exact (mul_eq_zero.mp h2).resolve_left hV

/-- A second field of weight -2 passes the symmetry. -/
theorem second_constant_allowed (B V t : ℝ) (ht : t ≠ 0) : (t^4*V)*(B/t^2) = t^2*(V*B) := by field_simp

/-- A vacuum energy rv of matter is added to s and brings A back into the ratio. -/
theorem matter_vacuum (A K s rv : ℝ) (hA : A ≠ 0) (hK : K ≠ 0) :
    A^2/K*s + rv = A^2/K*(s + K*rv/A^2) := by field_simp

#print axioms law_A_deriv
#print axioms A_const
#print axioms flux_exists
#print axioms closed_time_obstruction
#print axioms weight_rest
#print axioms lambda_forbidden
#print axioms second_constant_allowed
#print axioms matter_vacuum
end SXP1B
