import Mathlib
/-! # VAP: drops and their vapour
* `thins`: with a fixed pressure `P`, energy density plus pressure times volume never changes while space grows (energy balance d(eps V) = -P dV), so it thins like matter.
* `drops_collide`: drops (radius R, density e, cold mean density rc) whose surfaces give off at most 3 P c/4 per area and keep up with 3 H (3 P + P) per volume
  have a collision cross-section per mass of at least 16 H/(rc c), whatever P is.
* `not_fixed`: for every kappa > 0 there is a pressure P > 0 that gives it: the picture does not fix kappa.
Lean certifies the algebra, not the premises. -/
open Real
noncomputable section
namespace VAP

theorem thins {eps V : ℝ → ℝ} {P : ℝ} (hd : Differentiable ℝ (fun t => eps t * V t)) (hV : Differentiable ℝ V)
    (balance : ∀ t, deriv (fun t => eps t * V t) t = -P * deriv V t) (s t : ℝ) : (eps s + P) * V s = (eps t + P) * V t := by
  have hD : Differentiable ℝ (fun t => eps t * V t + P * V t) := hd.add (hV.const_mul P)
  have h0 : ∀ t, deriv (fun t => eps t * V t + P * V t) t = 0 := by
    intro t
    rw [deriv_fun_add (hd t) ((hV t).const_mul P), balance t, deriv_const_mul P (hV t)]; ring
  have := is_const_of_deriv_eq_zero hD h0 s t
  have h2 : eps s * V s + P * V s = eps t * V t + P * V t := this
  linarith

/-- number of drops per volume rc/((4/3) pi R^3 e), surface 4 pi R^2 each -/
theorem drops_collide {R e rc P c H : ℝ} (hR : 0 < R) (he : 0 < e) (hrc : 0 < rc) (hP : 0 < P) (hc : 0 < c)
    (keep_up : 3 * H * (3 * P + P) ≤ rc / (4 / 3 * π * R ^ 3 * e) * (4 * π * R ^ 2) * (3 * P * c / 4)) :
    16 * H / (rc * c) ≤ 4 * π * R ^ 2 / (4 / 3 * π * R ^ 3 * e) := by
  have hp := Real.pi_pos
  have e1 : rc / (4 / 3 * π * R ^ 3 * e) * (4 * π * R ^ 2) * (3 * P * c / 4) = P * (9 / 4 * rc * c / (R * e)) := by field_simp; ring
  have e2 : 4 * π * R ^ 2 / (4 / 3 * π * R ^ 3 * e) = 3 / (R * e) := by field_simp
  rw [e1] at keep_up
  have k : 12 * H ≤ 9 / 4 * rc * c / (R * e) := by
    have : P * (12 * H) ≤ P * (9 / 4 * rc * c / (R * e)) := by linarith
    exact le_of_mul_le_mul_left this hP
  rw [le_div_iff₀ (by positivity)] at k
  rw [e2, div_le_div_iff₀ (by positivity) (by positivity)]
  linarith

theorem not_fixed {G rho c kap : ℝ} (hG : 0 < G) (hr : 0 < rho) (hc : 0 < c) (hk : 0 < kap) :
    ∃ P : ℝ, 0 < P ∧ 4 * π * G * P = (kap * c) ^ 2 * (G * rho) := by
  have hp := Real.pi_pos
  exact ⟨(kap * c) ^ 2 * rho / (4 * π), by positivity, by field_simp⟩

end VAP
#print axioms VAP.thins
#print axioms VAP.drops_collide
#print axioms VAP.not_fixed
