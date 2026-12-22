import FEX2_Main
import Mathlib

/-! FEX2 with G and a0 written out, and three consequences. `field_determines` and `not_hollow` were first proved by the independent reviewer.
g is the gradient of the potential and points outward; the acceleration of a star is -g. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX2
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves Round)

/-- the coefficients for which the equation reads div ( |g| g / (a0 + |g|) ) = 4 pi G rho -/
def law (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) : SOB1.Coef := ⟨a0 ^ 2 / (8 * Real.pi * G), a0, by have := Real.pi_pos; positivity, ha⟩

lemma law_d (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) : 2 * (law G a0 hG ha).c / (law G a0 hG ha).a0 ^ 2 = (4 * Real.pi * G)⁻¹ := by
  have := Real.pi_pos
  change 2 * (a0 ^ 2 / (8 * Real.pi * G)) / a0 ^ 2 = _
  field_simp; norm_num

/-- the field equation in its usual form, tested with every smooth function of compact support -/
theorem equation (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ : Space → ℝ} {g : Space → Space} (h : Solves (law G a0 hG ha) ρ g) :
    ∀ φ, Test φ → (∫ x, inner ℝ ((‖g x‖ / (a0 + ‖g x‖)) • g x) (gradient φ x)) = - (4 * Real.pi * G) * ∫ x, ρ x * φ x := by
  intro φ hφ
  have h2 := (h φ hφ).2
  have e : (fun x => inner ℝ ((law G a0 hG ha).Df (g x)) (gradient φ x)) =
      fun x => (4 * Real.pi * G)⁻¹ * inner ℝ ((‖g x‖ / (a0 + ‖g x‖)) • g x) (gradient φ x) := by
    funext x
    have : (law G a0 hG ha).Df (g x) = (4 * Real.pi * G)⁻¹ • ((‖g x‖ / (a0 + ‖g x‖)) • g x) := by
      rw [FEX1.A23.Df_eq, smul_smul, law_d]; rfl
    rw [this, real_inner_smul_left]
  rw [e, integral_const_mul] at h2
  have hp : (4 * Real.pi * G) ≠ 0 := by have := Real.pi_pos; positivity
  rw [inv_mul_eq_iff_eq_mul₀ hp] at h2
  rw [h2]; ring

/-- the law at every radius of a round body: g^2/(a0 + g) = G M(r)/r^2 -/
theorem round_law (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) {ρ : Space → ℝ} {p : Space → Space} (h : Round (law G a0 hG ha) ρ p) :
    ∀ x, x ≠ 0 → ‖p x‖ ^ 2 / (a0 + ‖p x‖) = G * (∫ y in ball 0 ‖x‖, ρ y) / ‖x‖ ^ 2 := by
  intro x hx
  have h1 := h.law x hx
  rw [law_d] at h1
  have hp := Real.pi_pos
  have hx' : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
  rw [← h1]
  change _ = G * (4 * Real.pi * ‖x‖ ^ 2 * (4 * Real.pi * G)⁻¹ * (‖p x‖ ^ 2 / (a0 + ‖p x‖))) / ‖x‖ ^ 2
  field_simp

/-- two bodies with the same field are the same body -/
theorem field_determines (K : SOB1.Coef) {f1 f2 : Space → ℝ} {g1 g2 : Space → Space} (h1 : Continuous f1) (h2 : Continuous f2)
    (s1 : Solves K f1 g1) (s2 : Solves K f2 g2) (e : g1 =ᵐ[volume] g2) : f1 = f2 := by
  have key : ∀ φ, Test φ → (∫ x, f1 x * φ x) = ∫ x, f2 x * φ x := by
    intro φ hφ
    have a := (s1 φ hφ).2
    have b := (s2 φ hφ).2
    have c : (∫ x, inner ℝ (K.Df (g1 x)) (gradient φ x)) = ∫ x, inner ℝ (K.Df (g2 x)) (gradient φ x) :=
      integral_congr_ae (e.mono fun x hx => by simp only [hx])
    linarith
  have hz : ∀ᵐ x ∂(volume : Measure Space), f1 x = f2 x := by
    apply ae_eq_of_integral_contDiff_smul_eq h1.locallyIntegrable h2.locallyIntegrable
    intro φ hφ hc
    simpa only [smul_eq_mul, mul_comm] using key φ ⟨hφ, hc⟩
  exact (Continuous.ae_eq_iff_eq volume h1 h2).1 hz

/-- where there is matter the field is not zero -/
theorem not_hollow (K : SOB1.Coef) {f : Space → ℝ} (hf : Continuous f) {x0 : Space} (hx : 0 < f x0) {g : Space → Space}
    (s : Solves K f g) : ¬ g =ᵐ[volume] 0 := by
  intro h
  have s0 : Solves K (fun _ => 0) (0 : Space → Space) := by
    intro φ _
    simp [SOB1.Coef.Df]
  have := congrFun (field_determines K hf continuous_const s s0 h) x0
  linarith
end FEX2
#print axioms FEX2.equation
#print axioms FEX2.round_law
#print axioms FEX2.field_determines
#print axioms FEX2.not_hollow
