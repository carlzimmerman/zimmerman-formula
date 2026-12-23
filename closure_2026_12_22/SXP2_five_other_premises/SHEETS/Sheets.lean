import Mathlib
/-! SXP2 SHEETS. States S are arbitrary: number, spacing, tilt, shape of the sheets. -/
namespace SXP2Sheets

/-- S3, local. `a` stands for g^2/(8 pi G), `f` for the open share along the pull, `e` for the sheets' energy. -/
theorem share_falls {S : Type*} (f e : S → ℝ) {a₁ a₂ : ℝ} (ha : a₁ < a₂) (s₁ s₂ : S)
    (h₁ : ∀ s, a₁ * f s₁ + e s₁ ≤ a₁ * f s + e s)
    (h₂ : ∀ s, a₂ * f s₂ + e s₂ ≤ a₂ * f s + e s) : f s₂ ≤ f s₁ := by
  have h := h₁ s₂
  have k := h₂ s₁
  by_contra hc
  rw [not_le] at hc
  nlinarith [mul_pos (sub_pos.mpr ha) (sub_pos.mpr hc)]

/-- S3, whole system: with the potential solved for, the total is `E - m R`, m = M^2/2.
The response per mass `R` never falls as the mass grows. -/
theorem response_grows {S : Type*} (R E : S → ℝ) {m₁ m₂ : ℝ} (hm : m₁ < m₂) (s₁ s₂ : S)
    (h₁ : ∀ s, E s₁ - m₁ * R s₁ ≤ E s - m₁ * R s)
    (h₂ : ∀ s, E s₂ - m₂ * R s₂ ≤ E s - m₂ * R s) : R s₁ ≤ R s₂ := by
  have h := h₁ s₂
  have k := h₂ s₁
  by_contra hc
  rw [not_le] at hc
  nlinarith [mul_pos (sub_pos.mpr hm) (sub_pos.mpr hc)]

/-- A share that falls makes the pull grow at least as fast as Newton's pull `f g`. -/
theorem pull_at_least_linear {g₁ g₂ f₁ f₂ : ℝ} (hg₁ : 0 < g₁) (hg : g₁ < g₂) (hf₂ : 0 < f₂)
    (hf : f₂ ≤ f₁) : (f₂ * g₂) / (f₁ * g₁) ≤ g₂ / g₁ := by
  have hf₁ : 0 < f₁ := lt_of_lt_of_le hf₂ hf
  rw [div_le_div_iff₀ (mul_pos hf₁ hg₁) hg₁]
  have : 0 < g₂ * g₁ := mul_pos (hg₁.trans hg) hg₁
  nlinarith [mul_le_mul_of_nonneg_right hf this.le]

/-- No sheet energy whatever gives form B's share g/(a0+g) at two pulls as a least total. -/
theorem not_form_B {S : Type*} (f e : S → ℝ) {c a0 g₁ g₂ : ℝ} (hc : 0 < c) (h0 : 0 < a0)
    (hg₁ : 0 < g₁) (hg : g₁ < g₂) (s₁ s₂ : S)
    (h₁ : ∀ s, c * g₁ ^ 2 * f s₁ + e s₁ ≤ c * g₁ ^ 2 * f s + e s)
    (h₂ : ∀ s, c * g₂ ^ 2 * f s₂ + e s₂ ≤ c * g₂ ^ 2 * f s + e s)
    (b₁ : f s₁ = g₁ / (a0 + g₁)) (b₂ : f s₂ = g₂ / (a0 + g₂)) : False := by
  have hlt : c * g₁ ^ 2 < c * g₂ ^ 2 :=
    mul_lt_mul_of_pos_left (by nlinarith) hc
  have h := share_falls f e hlt s₁ s₂ h₁ h₂
  rw [b₁, b₂, div_le_div_iff₀ (by linarith) (by linarith)] at h
  nlinarith

/-- S2: the mean potential -GM ln(Ro/r)/r has the mean pull GM (1 + ln(Ro/r))/r^2. -/
theorem mean_pull {GM Ro r : ℝ} (hr : 0 < r) :
    HasDerivAt (fun x => -(GM * (Real.log Ro - Real.log x)) / x)
      (GM * (1 + (Real.log Ro - Real.log r)) / r ^ 2) r := by
  have hl : HasDerivAt (fun x => -(GM * (Real.log Ro - Real.log x))) (GM / r) r := by
    have k := (((Real.hasDerivAt_log hr.ne').const_sub (Real.log Ro)).const_mul GM).neg
    refine k.congr_deriv ?_
    ring
  have h : HasDerivAt (fun x => -(GM * (Real.log Ro - Real.log x)) / x)
      ((GM / r * r - -(GM * (Real.log Ro - Real.log r)) * 1) / r ^ 2) r :=
    hl.div (hasDerivAt_id' r) hr.ne'
  refine h.congr_deriv ?_
  rw [div_mul_cancel₀ GM hr.ne']
  ring

#print axioms share_falls
#print axioms response_grows
#print axioms pull_at_least_linear
#print axioms not_form_B
#print axioms mean_pull
end SXP2Sheets
