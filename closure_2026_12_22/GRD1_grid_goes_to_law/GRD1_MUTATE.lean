import GRD1_Main

/-! GRD1: each altered statement must be refused as a consequence of the finished theorem. This file must give exactly five errors, one per `example`. -/
open MeasureTheory
namespace GRD1.Mut

/-- M3: the neighbour condition is dropped; only the widest cell goes to 0 -/
def M3 (K : SOB1.Coef) : Prop :=
  ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, Continuous ρ → ∀ b : ℝ × ℝ → ℝ, ContDiff ℝ 1 b →
  ∃ (w : ℝ × ℝ → ℝ) (G : ℝ × ℝ → Ve 2), Potential X Z b w G ∧
    (∀ w' G', Potential X Z b w' G' → aqual K X Z ρ w G ≤ aqual K X Z ρ w' G') ∧
    (∀ w' G', Potential X Z b w' G' → aqual K X Z ρ w' G' ≤ aqual K X Z ρ w G → w' =ᵐ[mu X Z] w ∧ G' =ᵐ[mu X Z] G) ∧
    (∀ φ, Test X Z φ → Integrable (fun p => inner ℝ (K.Df (G p)) (grad φ p)) (mu X Z) ∧
      (∫ p, inner ℝ (K.Df (G p)) (grad φ p) ∂mu X Z) = - ∫ p, ρ p * φ p ∂mu X Z) ∧
    ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, (∀ i < g.R.N, g.R.d i ≤ e) ∧ (∀ j < g.z.N, g.z.d j ≤ e) → ∀ M, g.Mass ρ M e →
      (∃ v, ∀ v', g.energy K b M v ≤ g.energy K b M v') ∧
      (∀ v₁ v₂, (∀ v', g.energy K b M v₁ ≤ g.energy K b M v') → (∀ v', g.energy K b M v₂ ≤ g.energy K b M v') →
        ∀ i < g.R.N, ∀ j < g.z.N, v₁ i j = v₂ i j) ∧
      ∀ v, (∀ v', g.energy K b M v ≤ g.energy K b M v' + e) →
        |g.energy K b M v - aqual K X Z ρ w G| ≤ ε ∧
        eLpNorm (fun p => g.pot v p - w p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
        eLpNorm (fun p => g.fieldR b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
        eLpNorm (fun p => g.fieldz b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε

example (K : SOB1.Coef) : Alt.M1 K := solverGoesToLaw K
example (K : SOB1.Coef) : Alt.M2 K := solverGoesToLaw K
example (K : SOB1.Coef) : M3 K := solverGoesToLaw K
example (K : SOB1.Coef) : Alt.M4 K := solverGoesToLaw K
example (K : SOB1.Coef) : Alt.M4b K := solverGoesToLaw K

end GRD1.Mut
