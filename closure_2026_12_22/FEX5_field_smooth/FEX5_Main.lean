import FEX5_Join
import FEX5_S
import FEX5_F
import FEX5_R
import FEX5_C
import FEX5_L2
import FEX5_L3
import FEX5_L4
import FEX4_Smooth
import FEX2_Physical

/-! FEX5: the two targets, for every K, with no premise and no cited theorem. -/
noncomputable section
open MeasureTheory Metric
open scoped ContDiff
open Astra63.Gap (Space)

/-- around every point the flux of a solution settles to a constant faster than the radius -/
theorem FEX5.fluxDecay_all (K : SOB1.Coef) : FEX5.FluxDecay K :=
  FEX5.fluxDecay (FEX5.radialFlux (FEX5.radialFluxSmooth FEX5.sphereGap) FEX5.smoothPair) FEX5.fluxIdentity FEX5.ballPoincare K (FEX5.regularised K)
    (FEX5.secondDerivatives FEX5.stiffnessAlgebra FEX5.smoothPair K)

/-- target 1: the statement named as open in FEX4, word for word -/
theorem FEX5.interiorC1 (K : SOB1.Coef) : FEX4.InteriorC1 K :=
  FEX5.join K (FEX5.fluxDecay_all K) FEX5.continuousVersion (FEX5.readBack K) FEX5.classicalPotential

/-- target 2: an isolated body (continuous density >= 0 of compact support, round or not) has exactly one continuous field, at every point the gradient of a C^1 potential -/
theorem FEX5.oneSmoothField (K : SOB1.Coef) : FEX4.OneSmoothField K := FEX4.smoothFromOneTheorem K (FEX5.interiorC1 K)

/-- target 2 with G and a0 written out: div ( |g| g / (a0 + |g|) ) = 4 pi G rho. The acceleration of a star is -g. -/
theorem FEX5.physical (G a0 : ℝ) (hG : 0 < G) (ha : 0 < a0) (ρ : Space → ℝ) (hc : Continuous ρ) (hs : HasCompactSupport ρ) (h0 : ∀ x, 0 ≤ ρ x) :
    ∃ g : Space → Space, Continuous g ∧ (∃ u : Space → ℝ, ContDiff ℝ 1 u ∧ ∀ x, gradient (𝕜 := ℝ) u x = g x) ∧
      (∀ φ, FEX1.Test φ → (∫ x, inner ℝ ((‖g x‖ / (a0 + ‖g x‖)) • g x) (gradient φ x)) = - (4 * Real.pi * G) * ∫ x, ρ x * φ x) ∧
      FEX2.Isolated (FEX2.law G a0 hG ha) ρ g ∧ ∀ g', FEX2.Isolated (FEX2.law G a0 hG ha) ρ g' → Continuous g' → g' = g := by
  obtain ⟨g, g1, g2, g3, g4⟩ := FEX5.oneSmoothField (FEX2.law G a0 hG ha) ρ hc hs h0
  exact ⟨g, g2, g3, FEX2.equation G a0 hG ha g1.2.1, g1, g4⟩

#print axioms FEX5.fluxDecay_all
#print axioms FEX5.interiorC1
#print axioms FEX5.oneSmoothField
#print axioms FEX5.physical
