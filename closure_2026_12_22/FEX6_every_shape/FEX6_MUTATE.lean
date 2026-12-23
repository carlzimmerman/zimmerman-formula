import FEX6_Main

/-! FEX6, altered statements. Lean must refuse every one of them: the proofs prove what is written in the statement file and nothing stronger. -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)
open FEX2 (Isolated)

-- 1. twice the mass in the flat curve
example (K : SOB1.Coef) : ∀ (f : Space → ℝ) (g : Space → Space), FEX6.Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
    Tendsto (fun x : Space => ‖x‖ • g x - FEX6.flat K (2 * ∫ y, f y) • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0) := FEX6.flatFarAway_all K
-- 2. no self-force without isolation: a body in the pull of others IS pushed
example (K : SOB1.Coef) : ∀ (f : Space → ℝ) (g : Space → Space), FEX6.Body f → (∀ x, 0 ≤ f x) → ((∃ u, Potential u g) ∧ Solves K f g) → Continuous g →
    (∫ x, f x • g x) = 0 := FEX6.noSelfForce_all K
-- 3. one instead of two thirds in the virial
example (K : SOB1.Coef) : ∀ (f : Space → ℝ) (g : Space → Space), FEX6.Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
    Integrable (fun x => FEX6.excess K (g x)) volume ∧ (∀ x, 0 ≤ FEX6.excess K (g x)) ∧
    (∫ x, f x * inner ℝ (g x) x) = 1 * (∫ y, f y) * FEX6.flat K (∫ y, f y) + ∫ x, FEX6.excess K (g x) := FEX6.virial_all K
-- 4. a flux that falls as the cube of the distance
example (K : SOB1.Coef) : ∀ (f : Space → ℝ) (g : Space → Space), FEX6.Body f → (∀ x, 0 ≤ f x) → Isolated K f g → Continuous g →
    Tendsto (fun x : Space => ‖x‖ ^ 3 • K.Df (g x) - ((∫ y, f y) / (4 * Real.pi)) • (‖x‖⁻¹ • x)) (cocompact Space) (𝓝 0) := FEX6.fluxFar_all K
