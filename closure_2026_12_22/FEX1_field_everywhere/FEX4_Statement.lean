import FEX2_Statement

/-! FEX4, frozen statements: what is left of row S2b is ONE classical theorem. Nothing is proved here. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
namespace FEX4
open Astra63.Gap (Space)
open FEX1 (Potential Solves Round)
open FEX2 (Isolated)

/-- NOT PROVED anywhere in this repository; carried as a hypothesis, never as an axiom. Interior smoothness of weak solutions: on every ball the potential has a
C^1 version whose gradient is the field. On paper: Lieberman, Comm. PDE 16 (1991) 311, Thm 1.7, with the local boundedness of weak solutions. Not read at equation level. -/
def InteriorC1 (K : SOB1.Coef) : Prop := ∀ (f : Space → ℝ) (u : Space → ℝ) (g : Space → Space), Continuous f → HasCompactSupport f →
  Potential u g → Solves K f g → ∀ R : ℝ, 0 < R → ∃ φ : Space → ℝ, ContDiffOn ℝ 1 φ (ball 0 R) ∧
    ∀ᵐ x : Space ∂volume, x ∈ ball (0 : Space) R → φ x = u x ∧ gradient (𝕜 := ℝ) φ x = g x

/-- the classical picture: exactly one CONTINUOUS field, the gradient at every point of a C^1 potential; "exactly one" now at every point -/
def OneSmoothField (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  ∃ g, Isolated K f g ∧ Continuous g ∧ (∃ u, ContDiff ℝ 1 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) ∧ ∀ g', Isolated K f g' → Continuous g' → g' = g

/-- target 1: the one named theorem closes the rest -/
def SmoothFromOneTheorem (K : SOB1.Coef) : Prop := InteriorC1 K → OneSmoothField K

/-- target 2, with NO unproved premise: a round smooth body has exactly one continuous field, and it is the law at every point -/
def RoundSmooth (K : SOB1.Coef) : Prop := ∀ f : Space → ℝ, ContDiff ℝ ∞ f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
  (∀ x y, ‖x‖ = ‖y‖ → f x = f y) → ∃ p, Round K f p ∧ Isolated K f p ∧ Continuous p ∧ ∀ g, Isolated K f g → Continuous g → g = p
end FEX4
