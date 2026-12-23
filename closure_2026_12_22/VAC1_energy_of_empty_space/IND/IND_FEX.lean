import FEX2_Physical
/-! # IND_FEX: ordinary matter of ANY shape, for every kappa
Uses the certified chain of closure_2026_12_22/FEX1_field_everywhere (FEX2.oneField); nothing of it is repeated here. Compile with `build_fex.sh`.
The field equation is meant in the weak sense (tested with smooth functions), without stiffness, vacuum push or edge. `f`: matter density. -/
noncomputable section
open MeasureTheory
open Astra63.Gap (Space)
namespace INDFEX

/-- for every kappa > 0 and every continuous matter density that ends somewhere there is exactly one field of an isolated body, at a0 = kappa c sqrt(G rho) -/
theorem any_shape {G c r κ : ℝ} (hG : 0 < G) (hc : 0 < c) (hr : 0 < r) (hk : 0 < κ) :
    ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
      ∃ g, FEX2.Isolated (FEX2.law G (κ * c * √(G * r)) hG (by positivity)) f g ∧
        (∀ φ, FEX1.Test φ → (∫ x, inner ℝ ((‖g x‖ / (κ * c * √(G * r) + ‖g x‖)) • g x) (gradient φ x)) = -(4 * Real.pi * G) * ∫ x, f x * φ x) ∧
        ∀ g', FEX2.Isolated (FEX2.law G (κ * c * √(G * r)) hG (by positivity)) f g' → g' =ᵐ[volume] g := by
  intro f h1 h2 h3
  obtain ⟨g, hg, hu⟩ := FEX2.oneField (FEX2.law G (κ * c * √(G * r)) hG (by positivity)) f h1 h2 h3
  exact ⟨g, hg, FEX2.equation G _ hG (by positivity) hg.2.1, hu⟩
end INDFEX
#print axioms INDFEX.any_shape
