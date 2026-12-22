import Mathlib

/-!
# TGC1: a state key for "thin gas does not feed the law" and the price of its depth

Lean certifies that the conclusions follow from the premises. It does not certify the premises, and it does not certify that nature uses such a key.
Gas of density `ρ` has the extra energy `C ρ * η` per unit volume; `κ = C'` is its coupling (0 thin, 1 settled), `η` the extra potential (below zero in a galaxy, measured from its far value), `s ρ = dP/dρ` the squared thermal speed along the gas's path, at most `c2`.

1. `force_form`: the force of such a key is that of the field on the charge `C` plus the gradient of a pressure `(ρ κ - C) η`.
2. `depth_bound`: if the chemical potential `c2 log ρ + κ η` never falls between the thin density `ρ₁` and the settled one `ρ₂`, the depth is at most `c2 log (ρ₂ / ρ₁)`.
3. `depth_bound_speed`: the same from the squared speed of sound with the key, `s ρ + ρ κ' η`, being nowhere negative, for any key and any path.
4. `gap`: a deeper galaxy has a density on the way at which the squared speed of sound is negative: smooth gas there clumps at every size.
5. `best_key`: the key that rises evenly in `log ρ` reaches the bound, so the bound cannot be improved.

6. `dense_floor`: settled gas at rest is at least `|η| / c2` times denser than the density up to which gas is thin.

Not covered: gas that is not in one phase, magnetic fields, turbulence, the size of `η`, all data.
-/

open Real Set

noncomputable section

namespace TGC1

/-- the force of a state key along a line: field on the charge plus a pressure gradient. `r' , e'` = slopes of density and potential, `k'` = slope of the key -/
theorem force_form {r C e : ℝ → ℝ} {k : ℝ → ℝ} {x r' e' k' : ℝ} (hr : HasDerivAt r r' x) (he : HasDerivAt e e' x) (hC : HasDerivAt C (k (r x)) (r x)) (hk : HasDerivAt k k' (r x)) :
    HasDerivAt (fun t => (r t * k (r t) - C (r t)) * e t) (r x * k (r x) * e' + r x * k' * r' * e x - C (r x) * e') x := by
  have h1 := (hr.mul (hk.comp x hr)).sub (hC.comp x hr)
  refine (h1.mul he).congr_deriv ?_
  simp only [Function.comp, Pi.sub_apply, Pi.mul_apply]; ring

theorem depth_bound {c2 η ρ₁ ρ₂ : ℝ} {κ : ℝ → ℝ} (h1 : 0 < ρ₁) (h12 : ρ₁ < ρ₂) (thin : κ ρ₁ = 0) (settled : κ ρ₂ = 1) (stable : MonotoneOn (fun ρ => c2 * log ρ + κ ρ * η) (Icc ρ₁ ρ₂)) :
    -η ≤ c2 * log (ρ₂ / ρ₁) := by
  have h := stable (left_mem_Icc.2 h12.le) (right_mem_Icc.2 h12.le) h12.le
  simp only [thin, settled] at h
  rw [log_div (by linarith) h1.ne']; nlinarith

theorem depth_bound_speed {c2 η ρ₁ ρ₂ : ℝ} {κ κ' s : ℝ → ℝ} (h1 : 0 < ρ₁) (h12 : ρ₁ < ρ₂) (thin : κ ρ₁ = 0) (settled : κ ρ₂ = 1) (key : ∀ ρ ∈ Icc ρ₁ ρ₂, HasDerivAt κ (κ' ρ) ρ)
    (speed : ∀ ρ ∈ Icc ρ₁ ρ₂, s ρ ≤ c2) (stable : ∀ ρ ∈ Icc ρ₁ ρ₂, 0 ≤ s ρ + ρ * κ' ρ * η) : -η ≤ c2 * log (ρ₂ / ρ₁) := by
  have d : ∀ ρ ∈ Icc ρ₁ ρ₂, HasDerivAt (fun ρ => c2 * log ρ + κ ρ * η) (c2 * ρ⁻¹ + κ' ρ * η) ρ := fun ρ hρ =>
    ((hasDerivAt_log (lt_of_lt_of_le h1 hρ.1).ne').const_mul c2).add ((key ρ hρ).mul_const η)
  refine depth_bound h1 h12 thin settled (monotoneOn_of_deriv_nonneg (convex_Icc _ _) (fun ρ hρ => (d ρ hρ).continuousAt.continuousWithinAt) (fun ρ hρ => (d ρ (interior_subset hρ)).differentiableAt.differentiableWithinAt) fun ρ hρ => ?_)
  have hm := interior_subset hρ; have hp : 0 < ρ := lt_of_lt_of_le h1 hm.1
  rw [(d ρ hm).deriv]
  have h2 : c2 * ρ⁻¹ + κ' ρ * η = (c2 + ρ * κ' ρ * η) / ρ := by field_simp
  rw [h2]; exact div_nonneg (by linarith [speed ρ hm, stable ρ hm]) hp.le

theorem gap {c2 η ρ₁ ρ₂ : ℝ} {κ κ' s : ℝ → ℝ} (h1 : 0 < ρ₁) (h12 : ρ₁ < ρ₂) (thin : κ ρ₁ = 0) (settled : κ ρ₂ = 1) (key : ∀ ρ ∈ Icc ρ₁ ρ₂, HasDerivAt κ (κ' ρ) ρ)
    (speed : ∀ ρ ∈ Icc ρ₁ ρ₂, s ρ ≤ c2) (deep : c2 * log (ρ₂ / ρ₁) < -η) : ∃ ρ ∈ Icc ρ₁ ρ₂, s ρ + ρ * κ' ρ * η < 0 := by
  by_contra h; push Not at h
  exact absurd (depth_bound_speed h1 h12 thin settled key speed h) (not_le.2 deep)

/-- the even key -/
def even (ρ₁ ρ₂ ρ : ℝ) : ℝ := log (ρ / ρ₁) / log (ρ₂ / ρ₁)

theorem best_key {c2 η ρ₁ ρ₂ ρ : ℝ} (h1 : 0 < ρ₁) (h12 : ρ₁ < ρ₂) (hρ : 0 < ρ) :
    HasDerivAt (even ρ₁ ρ₂) (1 / (ρ * log (ρ₂ / ρ₁))) ρ ∧ (0 ≤ c2 + ρ * (1 / (ρ * log (ρ₂ / ρ₁))) * η ↔ -η ≤ c2 * log (ρ₂ / ρ₁)) := by
  have L : 0 < log (ρ₂ / ρ₁) := log_pos ((one_lt_div h1).2 h12)
  constructor
  · have h := (((hasDerivAt_id ρ).div_const ρ₁).log (div_pos hρ h1).ne').div_const (log (ρ₂ / ρ₁))
    unfold even; refine h.congr_deriv ?_
    simp only [id]; field_simp
  · have e : c2 + ρ * (1 / (ρ * log (ρ₂ / ρ₁))) * η = (c2 * log (ρ₂ / ρ₁) + η) / log (ρ₂ / ρ₁) := by field_simp
    rw [e, le_div_iff₀ L, zero_mul]; constructor <;> intro h <;> linarith

/-- settled gas cannot be thin: with coupling 1 its pressure is `c2 ρ + (ρ - C) η`, and `ρ - C`, the matter that does not count, is at least the density `n` up to which gas is thin. At rest the pressure is not negative, so the density is at least `n` times depth over `c2` -/
theorem dense_floor {c2 η ρ C n : ℝ} (hc : 0 < c2) (deep : η ≤ 0) (thin : n ≤ ρ - C) (rest : 0 ≤ c2 * ρ + (ρ - C) * η) : n * (-η / c2) ≤ ρ := by
  rw [mul_div_assoc', div_le_iff₀ hc]; nlinarith [mul_nonneg (sub_nonneg.2 thin) (neg_nonneg.2 deep)]

end TGC1

#print axioms TGC1.force_form
#print axioms TGC1.depth_bound
#print axioms TGC1.depth_bound_speed
#print axioms TGC1.gap
#print axioms TGC1.best_key
#print axioms TGC1.dense_floor
