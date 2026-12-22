import FEX2_Statement
import Mathlib

/-! FEX2 control: without the finite-energy clause the field is NOT unique. In empty space both zero and any constant field
(a pull from far away) have a potential and solve the equation. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
namespace FEX2.Twins
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)

/-- twin 4: OneField with the finite-energy clause left out -/
def OneFieldAnyFar (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  ∃ g, ((∃ u, Potential u g) ∧ Solves K f g) ∧ ∀ g', ((∃ u, Potential u g') ∧ Solves K f g') → g' =ᵐ[volume] g

lemma grad_inner (φ : Space → ℝ) (x v : Space) : inner ℝ (gradient φ x) v = fderiv ℝ φ x v := by simp [gradient]

/-- integration by parts against a linear function -/
lemma ibp (L : Space →L[ℝ] ℝ) (ψ : Space → ℝ) (h : Test ψ) (v : Space) : (∫ x, L x * fderiv ℝ ψ x v) = - ∫ x, L v * ψ x := by
  have hc : Continuous fun x => fderiv ℝ ψ x v := (h.1.continuous_fderiv (by simp)).clm_apply continuous_const
  have hs : HasCompactSupport fun x => fderiv ℝ ψ x v := h.2.fderiv_apply ℝ v
  have hd : ∀ x, fderiv ℝ (fun y : Space => L y) x v = L v := by
    intro x; rw [show (fun y : Space => L y) = ⇑L from rfl, L.fderiv]
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (f := fun x : Space => L x) (g := ψ) (v := v)
    (by simp only [hd]; exact (h.1.continuous.integrable_of_hasCompactSupport h.2).const_mul _)
    ((L.continuous.mul hc).integrable_of_hasCompactSupport hs.mul_left)
    ((L.continuous.mul h.1.continuous).integrable_of_hasCompactSupport h.2.mul_left)
    (fun x _ => L.differentiableAt) (fun x _ => (h.1.differentiable (by simp)) x)
  simp only [hd] at this
  exact this

lemma int_deriv (ψ : Space → ℝ) (h : Test ψ) (v : Space) : (∫ x, fderiv ℝ ψ x v) = 0 := by
  have hc : Continuous fun x => fderiv ℝ ψ x v := (h.1.continuous_fderiv (by simp)).clm_apply continuous_const
  have hs : HasCompactSupport fun x => fderiv ℝ ψ x v := h.2.fderiv_apply ℝ v
  have := integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (μ := (volume : Measure Space)) (f := fun _ : Space => (1 : ℝ)) (g := ψ) (v := v)
    (by simp) (by simpa using hc.integrable_of_hasCompactSupport hs) (by simpa using h.1.continuous.integrable_of_hasCompactSupport h.2)
    (fun x _ => differentiableAt_const _) (fun x _ => (h.1.differentiable (by simp)) x)
  simpa using this

/-- a constant field has a potential and solves the equation of empty space -/
lemma const_ok (K : SOB1.Coef) (a : Space) : (∃ u, Potential u (fun _ => a)) ∧ Solves K (fun _ => 0) (fun _ => a) := by
  let L : Space →L[ℝ] ℝ := innerSL ℝ a
  have hL : ∀ v : Space, L v = inner ℝ a v := fun v => rfl
  refine ⟨⟨fun x => L x, ⟨L.continuous.aestronglyMeasurable, aestronglyMeasurable_const, fun R => ?_, fun R => ?_, fun ψ hψ v => ?_⟩⟩, fun φ hφ => ?_⟩
  · exact ((L.continuous.pow 2).continuousOn.integrableOn_compact (isCompact_closedBall (0 : Space) R)).mono_set ball_subset_closedBall
  · exact integrableOn_const (measure_ball_lt_top).ne
  · simp only [grad_inner]
    rw [ibp L ψ hψ v]
    congr 1; congr 1; funext x; rw [hL]; ring
  · have e : (fun x => inner ℝ (K.Df a) (gradient φ x)) = fun x => fderiv ℝ φ x (K.Df a) := by
      funext x; rw [real_inner_comm, grad_inner]
    have hc : Continuous fun x => fderiv ℝ φ x (K.Df a) := (hφ.1.continuous_fderiv (by simp)).clm_apply continuous_const
    refine ⟨by rw [e]; exact hc.integrable_of_hasCompactSupport (hφ.2.fderiv_apply ℝ _), ?_⟩
    rw [e, int_deriv φ hφ]; simp

theorem twin4 (K : SOB1.Coef) : ¬ OneFieldAnyFar K := by
  intro h
  obtain ⟨g, -, hu⟩ := h (fun _ => 0) continuous_const HasCompactSupport.zero (fun _ => le_rfl)
  have h1 := hu _ (const_ok K 0)
  have h2 := hu _ (const_ok K (EuclideanSpace.single 0 1))
  have h3 : ∀ᵐ x : Space ∂volume, (0 : Space) = EuclideanSpace.single 0 1 := by
    filter_upwards [h1, h2] with x a b
    exact a.trans b.symm
  obtain ⟨x, hx⟩ := h3.exists
  have := congrArg (fun y : Space => y 0) hx
  simp at this
end FEX2.Twins
#print axioms FEX2.Twins.twin4
