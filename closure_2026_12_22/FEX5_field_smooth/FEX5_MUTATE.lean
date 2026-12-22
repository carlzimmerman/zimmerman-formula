import FEX5_Main

/-! FEX5, altered statements. Lean must refuse every one of them: the proofs prove what is written in the statement file and nothing stronger. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
open Astra63.Gap (Space)

-- 1. smoothness of ANY potential, without the law's equation
example (K : SOB1.Coef) : ∀ (f : Space → ℝ) (u : Space → ℝ) (g : Space → Space), Continuous f → HasCompactSupport f → FEX1.Potential u g → ∀ R : ℝ, 0 < R →
    ∃ φ : Space → ℝ, ContDiffOn ℝ 1 φ (ball 0 R) ∧ ∀ᵐ x : Space ∂volume, x ∈ ball (0 : Space) R → φ x = u x ∧ gradient (𝕜 := ℝ) φ x = g x := FEX5.interiorC1 K
-- 2. two derivatives instead of one
example (K : SOB1.Coef) : ∀ f : Space → ℝ, Continuous f → HasCompactSupport f → (∀ x, 0 ≤ f x) →
    ∃ g, FEX2.Isolated K f g ∧ Continuous g ∧ (∃ u, ContDiff ℝ 2 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) ∧ ∀ g', FEX2.Isolated K f g' → Continuous g' → g' = g := FEX5.oneSmoothField K
-- 3. a stiffness ratio of four instead of two
example : ∀ (s : FEX5.Mat) (n : Space) (m τ : ℝ), (∀ i j, s i j = s j i) → ‖n‖ = 1 → 0 ≤ τ → τ ≤ 3 * m →
    FEX5.Good fun i => m • s i + (τ * inner ℝ (s i) n) • n := FEX5.stiffnessAlgebra
-- 4. the radial flux inequality without its room (1/2 in place of 17/20)
example : ∀ V : Space → Space, ContDiff ℝ ∞ V → ∀ (z : Space) (ρ : ℝ) (Ψ : ℝ → ℝ), ContDiff ℝ ∞ Ψ → (∀ t, ρ ^ 2 ≤ t → Ψ t = 0) →
    (∫ x, Ψ (‖x - z‖ ^ 2) * (FEX5.tr2 (FEX5.jac V x) - FEX5.dv (FEX5.jac V x) ^ 2)) ≤ 1 / 2 * ∫ x, |deriv Ψ (‖x - z‖ ^ 2)| *
      (‖x - z‖ ^ 2 * FEX5.hs (FEX5.jac V x) - ‖FEX5.along (FEX5.jac V x) (x - z)‖ ^ 2 + ‖FEX5.normal (FEX5.jac V x) (x - z) - FEX5.dv (FEX5.jac V x) • (x - z)‖ ^ 2) :=
  FEX5.radialFluxSmooth FEX5.sphereGap
