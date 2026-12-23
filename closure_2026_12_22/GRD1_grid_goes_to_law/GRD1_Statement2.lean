import GRD1_Statement

/-! GRD1, additions made after the freeze and before their proofs (DEPARTURES.md): the frozen targets ask for a continuous density. The graded SPARC rows have gas rings and bulge
shells, whose density jumps. So: the same targets for every density that is square integrable, with cell masses that are right in the mean square; and the solver's own cell masses. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1

/-- the cell masses are right in the mean square: the sum over the cells of (mass error)^2 / volume is at most e^2 -/
def Grid.MassL2 {X Z : ℝ} (g : Grid X Z) (ρ : ℝ × ℝ → ℝ) (M : ℕ → ℕ → ℝ) (e : ℝ) : Prop :=
  ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, (M i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) ^ 2 / (g.ring i * g.z.d j) ≤ e ^ 2

/-- PART W for square integrable densities -/
def WeightsL2 (K : SOB1.Coef) : Prop := ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, MemLp ρ 2 (mu X Z) → ∃ C : ℝ, ∀ e, 0 ≤ e → ∀ g : Grid X Z, g.Fine e →
  ∀ M, g.MassL2 ρ M e → ∀ (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ),
    |g.energy K b M v - ((∫ p, K.Pf (g.fieldR b v p) ∂mu X Z) / 2 + (∫ p, K.Pf (g.fieldz b v p) ∂mu X Z) / 2 + ∫ p, ρ p * g.pot v p ∂mu X Z)|
      ≤ C * e * (1 + (∫ p, g.pot v p ^ 2 ∂mu X Z) + ∫ p, ‖g.fieldR b v p‖ ^ 2 ∂mu X Z)

/-- TARGET 1 for square integrable densities -/
def SolverGoesToLawL2 (K : SOB1.Coef) : Prop :=
  ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, MemLp ρ 2 (mu X Z) → ∀ b : ℝ × ℝ → ℝ, ContDiff ℝ 1 b →
  ∃ (w : ℝ × ℝ → ℝ) (G : ℝ × ℝ → Ve 2), Potential X Z b w G ∧
    (∀ w' G', Potential X Z b w' G' → aqual K X Z ρ w G ≤ aqual K X Z ρ w' G') ∧
    (∀ w' G', Potential X Z b w' G' → aqual K X Z ρ w' G' ≤ aqual K X Z ρ w G → w' =ᵐ[mu X Z] w ∧ G' =ᵐ[mu X Z] G) ∧
    (∀ φ, Test X Z φ → Integrable (fun p => inner ℝ (K.Df (G p)) (grad φ p)) (mu X Z) ∧
      (∫ p, inner ℝ (K.Df (G p)) (grad φ p) ∂mu X Z) = - ∫ p, ρ p * φ p ∂mu X Z) ∧
    ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, g.Fine e → ∀ M, g.MassL2 ρ M e →
      (∃ v, ∀ v', g.energy K b M v ≤ g.energy K b M v') ∧
      (∀ v₁ v₂, (∀ v', g.energy K b M v₁ ≤ g.energy K b M v') → (∀ v', g.energy K b M v₂ ≤ g.energy K b M v') →
        ∀ i < g.R.N, ∀ j < g.z.N, v₁ i j = v₂ i j) ∧
      ∀ v, (∀ v', g.energy K b M v ≤ g.energy K b M v' + e) →
        |g.energy K b M v - aqual K X Z ρ w G| ≤ ε ∧
        eLpNorm (fun p => g.pot v p - w p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
        eLpNorm (fun p => g.fieldR b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
        eLpNorm (fun p => g.fieldz b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε

/-- TARGET 1b for square integrable densities -/
def GammaToLawL2 (K : SOB1.Coef) : Prop :=
  ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, MemLp ρ 2 (mu X Z) → ∀ b : ℝ × ℝ → ℝ, ContDiff ℝ 1 b →
  ∀ (g : ℕ → Grid X Z) (M : ℕ → ℕ → ℕ → ℝ) (e : ℕ → ℝ), Tendsto e atTop (𝓝 0) → (∀ n, (g n).Fine (e n)) → (∀ n, (g n).MassL2 ρ (M n) (e n)) →
    (∀ w, MemLp w 2 (mu X Z) → ∀ v : ℕ → ℕ → ℕ → ℝ, Tendsto (fun n => eLpNorm (fun p => (g n).pot (v n) p - w p) 2 (mu X Z)) atTop (𝓝 0) →
      ∀ c : ℝ, (∃ᶠ n in atTop, (g n).energy K b (M n) (v n) ≤ c) → ∃ G, Potential X Z b w G ∧ aqual K X Z ρ w G ≤ c) ∧
    ∀ w G, Potential X Z b w G → ∃ v : ℕ → ℕ → ℕ → ℝ,
      Tendsto (fun n => eLpNorm (fun p => (g n).pot (v n) p - w p) 2 (mu X Z)) atTop (𝓝 0) ∧
      Tendsto (fun n => (g n).energy K b (M n) (v n)) atTop (𝓝 (aqual K X Z ρ w G))

/-- TARGET 2 for square integrable densities -/
def SolutionInSpaceL2 (K : SOB1.Coef) : Prop :=
  ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, MemLp ρ 2 (mu X Z) → ∀ b : ℝ × ℝ → ℝ, ContDiff ℝ 1 b → ∀ w G, Potential X Z b w G →
    (∀ φ, Test X Z φ → (∫ p, inner ℝ (K.Df (G p)) (grad φ p) ∂mu X Z) = - ∫ p, ρ p * φ p ∂mu X Z) →
    ∀ η : Space → ℝ, ContDiff ℝ 1 η → HasCompactSupport η → tsupport η ⊆ {x | √(x 0 ^ 2 + x 1 ^ 2) < X ∧ |x 2| < Z} →
      (Integrable (fun x => inner ℝ (K.Df (lift G x)) (gradient η x)) ∧ Integrable (fun x => ρ (cyl x) * η x) ∧
        (∫ x, inner ℝ (K.Df (lift G x)) (gradient η x)) = - ∫ x, ρ (cyl x) * η x) ∧
      ∀ u : Space, Integrable (fun x => w (cyl x) * inner ℝ (gradient η x) u) ∧ Integrable (fun x => η x * inner ℝ (lift G x) u) ∧
        (∫ x, w (cyl x) * inner ℝ (gradient η x) u) = - ∫ x, η x * inner ℝ (lift G x) u

/-! ### The solver's own cell masses: 3 x 3 Gauss points in each cell (hlz1_core.Grid.cell_mass, divided by 2 pi) -/
def gx : Fin 3 → ℝ := ![-√(3 / 5), 0, √(3 / 5)]
def gw : Fin 3 → ℝ := ![5 / 9, 8 / 9, 5 / 9]
def Grid.gauss {X Z : ℝ} (g : Grid X Z) (ρ : ℝ × ℝ → ℝ) (i j : ℕ) : ℝ :=
  ∑ a, ∑ b, gw a * gw b / 4 * (ρ (g.R.c i + gx a * g.R.d i / 2, g.z.c j + gx b * g.z.d j / 2) * (g.R.c i + gx a * g.R.d i / 2)) * g.R.d i * g.z.d j

/-- for a continuous density the solver's own masses are as good as the frozen target asks -/
def GaussMass : Prop := ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, Continuous ρ → ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, g.Fine e → g.Mass ρ (g.gauss ρ) ε
/-- for a bounded density that is continuous at almost every point (rings, shells, sharp edges) they are right in the mean square -/
def GaussMassL2 : Prop := ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, Measurable ρ → (∃ B, ∀ p, |ρ p| ≤ B) → (∀ᵐ p ∂mu X Z, ContinuousAt ρ p) →
  ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, g.Fine e → g.MassL2 ρ (g.gauss ρ) ε

end GRD1
