import drv1_a25_join

/-! DRV1 A25: three altered statements given the true proofs. Lean must refuse all three. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
namespace DRV1.A25.Altered
open Astra63.Gap (Space)
open FEX1 (Solves)
open FEX2 (law)
open FEX6 (Body)

/-- J1 with twice the constant of gravity in the equation -/
theorem m1 : ∀ (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ φ : Space → ℝ), Body ρ → ContDiff ℝ 1 φ →
    (AtRest G a0 ρ φ ↔ Solves (law (2 * G) a0 (by positivity) ha) ρ (fun x => gradient (𝕜 := ℝ) φ x)) := restIsEquation

/-- J2 without asking of the second state that nothing else pulls -/
theorem m2 : ∀ (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ : Space → ℝ), Body ρ → (∀ x, 0 ≤ ρ x) →
    ∃ φ : Space → ℝ, ContDiff ℝ 1 φ ∧ AtRest G a0 ρ φ ∧ Alone G a0 hG ha ρ φ ∧
      ∀ ψ : Space → ℝ, ContDiff ℝ 1 ψ → AtRest G a0 ρ ψ → ∃ c : ℝ, ∀ x, ψ x = φ x + c := oneStateOfRest

/-- J3 with Newton's pull in place of the law's -/
theorem m3 : ∀ (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ φ : Space → ℝ), ContDiff ℝ ∞ ρ → HasCompactSupport ρ → (∀ x, 0 ≤ ρ x) →
    (∀ x y, ‖x‖ = ‖y‖ → ρ x = ρ y) → ContDiff ℝ 1 φ → AtRest G a0 ρ φ → Alone G a0 hG ha ρ φ → ∀ x : Space, x ≠ 0 →
      gradient (𝕜 := ℝ) φ x = (G * (∫ y in ball (0 : Space) ‖x‖, ρ y) / ‖x‖ ^ 2) • (‖x‖⁻¹ • x) := roundIsRowS4
end DRV1.A25.Altered
