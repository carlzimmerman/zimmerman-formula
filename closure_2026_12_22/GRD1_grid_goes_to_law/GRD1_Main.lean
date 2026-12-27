import GRD1_A4
import GRD1_D2
import GRD1_W
import GRD1_F
import GRD1_N
import GRD1_I4
import GRD1_J4
import GRD1_S5
import GRD1_G2
import GRD1_Altered

/-! GRD1: the targets for the solver's grid, put together from the parts. (The boxes, target 3, are in GRD1_Boxes.lean.) -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1

/-- target 1 for every square integrable density -/
theorem solverGoesToLawL2 (K : SOB1.Coef) : SolverGoesToLawL2 K :=
  (solverL2_of_parts K (abstractLimit K) sampling poincare (weightsL2 K) (latticeSolution K) smoothState sameWeakLimit).1
/-- target 1b for every square integrable density -/
theorem gammaToLawL2 (K : SOB1.Coef) : GammaToLawL2 K :=
  (solverL2_of_parts K (abstractLimit K) sampling poincare (weightsL2 K) (latticeSolution K) smoothState sameWeakLimit).2
/-- TARGET 1, as frozen -/
theorem solverGoesToLaw (K : SOB1.Coef) : SolverGoesToLaw K := (solver_of_L2 K ⟨solverGoesToLawL2 K, gammaToLawL2 K⟩).1
/-- TARGET 1b, as frozen -/
theorem gammaToLaw (K : SOB1.Coef) : GammaToLaw K := (solver_of_L2 K ⟨solverGoesToLawL2 K, gammaToLawL2 K⟩).2

/-- The solver as it runs: its own cell masses (3 x 3 points in every cell) and a density that is bounded and continuous at almost every point, so rings, shells and sharp edges are allowed.
There is exactly one solution (w, G) of the law's equation; the lattice has exactly one state of least energy; and every state within e of the least energy has its energy, its potential and
both of its face fields within ε of the law's, as soon as the grid is fine enough. -/
theorem solver_as_run (K : SOB1.Coef) (X Z : ℝ) (hX : 0 < X) (hZ : 0 < Z) (ρ : ℝ × ℝ → ℝ) (hm : Measurable ρ) (hB : ∃ B, ∀ p, |ρ p| ≤ B)
    (hc : ∀ᵐ p ∂mu X Z, ContinuousAt ρ p) (b : ℝ × ℝ → ℝ) (hb : ContDiff ℝ 1 b) :
    ∃ (w : ℝ × ℝ → ℝ) (G : ℝ × ℝ → Ve 2), Potential X Z b w G ∧
      (∀ w' G', Potential X Z b w' G' → aqual K X Z ρ w G ≤ aqual K X Z ρ w' G') ∧
      (∀ w' G', Potential X Z b w' G' → aqual K X Z ρ w' G' ≤ aqual K X Z ρ w G → w' =ᵐ[mu X Z] w ∧ G' =ᵐ[mu X Z] G) ∧
      (∀ φ, Test X Z φ → (∫ p, inner ℝ (K.Df (G p)) (grad φ p) ∂mu X Z) = - ∫ p, ρ p * φ p ∂mu X Z) ∧
      ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, g.Fine e →
        (∃ v, ∀ v', g.energy K b (g.gauss ρ) v ≤ g.energy K b (g.gauss ρ) v') ∧
        (∀ v₁ v₂, (∀ v', g.energy K b (g.gauss ρ) v₁ ≤ g.energy K b (g.gauss ρ) v') → (∀ v', g.energy K b (g.gauss ρ) v₂ ≤ g.energy K b (g.gauss ρ) v') →
          ∀ i < g.R.N, ∀ j < g.z.N, v₁ i j = v₂ i j) ∧
        ∀ v, (∀ v', g.energy K b (g.gauss ρ) v ≤ g.energy K b (g.gauss ρ) v' + e) →
          |g.energy K b (g.gauss ρ) v - aqual K X Z ρ w G| ≤ ε ∧
          eLpNorm (fun p => g.pot v p - w p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
          eLpNorm (fun p => g.fieldR b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
          eLpNorm (fun p => g.fieldz b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε := by
  obtain ⟨B, hB'⟩ := hB
  have hρ : MemLp ρ 2 (mu X Z) := MemLp.of_bound hm.aestronglyMeasurable B (Eventually.of_forall fun p => by rw [Real.norm_eq_abs]; exact hB' p)
  obtain ⟨w, G, h1, h2, h3, h4, h5⟩ := solverGoesToLawL2 K X Z hX hZ ρ hρ b hb
  refine ⟨w, G, h1, h2, h3, fun φ hφ => (h4 φ hφ).2, fun ε hε => ?_⟩
  obtain ⟨e₁, p₁, H⟩ := h5 ε hε
  obtain ⟨e₂, p₂, H'⟩ := gaussMassL2 X Z hX hZ ρ hm ⟨B, hB'⟩ hc e₁ p₁
  refine ⟨min e₁ e₂, lt_min p₁ p₂, fun g hg => ?_⟩
  have g₁ : g.Fine e₁ := ⟨hg.1.mono (min_le_left _ _), hg.2.mono (min_le_left _ _)⟩
  have g₂ : g.Fine e₂ := ⟨hg.1.mono (min_le_right _ _), hg.2.mono (min_le_right _ _)⟩
  obtain ⟨a₁, a₂, a₃⟩ := H g g₁ _ (H' g g₂)
  exact ⟨a₁, a₂, fun v hv => a₃ v fun v' => (hv v').trans (add_le_add le_rfl (min_le_left _ _))⟩

/-- M1 is false: with full face volumes the lattice goes to the law with twice the coupling, not to the law -/
theorem m1_false (K : SOB1.Coef) : ¬ Alt.M1 K := Alt.m1_false K (solverGoesToLaw _)
/-- M2 is false: a lattice without the wall values does not go to the solution with them -/
theorem m2_false (K : SOB1.Coef) : ¬ Alt.M2 K := Alt.m2_false K (solverGoesToLaw K) sampling poincare
/-- M4 is false, in the frozen form ... -/
theorem m4_false (K : SOB1.Coef) : ¬ Alt.M4 K := Alt.m4_false K (solverGoesToLaw K)
/-- ... and in the form that is sound by itself: a lattice with mass rho does not go to the law with -rho -/
theorem m4b_false (K : SOB1.Coef) : ¬ Alt.M4b K := Alt.m4b_false K (solverGoesToLaw K)

end GRD1

#print axioms GRD1.solverGoesToLaw
#print axioms GRD1.gammaToLaw
#print axioms GRD1.solutionInSpace
#print axioms GRD1.solverGoesToLawL2
#print axioms GRD1.gammaToLawL2
#print axioms GRD1.solutionInSpaceL2
#print axioms GRD1.solver_as_run
#print axioms GRD1.gaussMass
#print axioms GRD1.m1_false
#print axioms GRD1.m2_false
#print axioms GRD1.m4_false
#print axioms GRD1.m4b_false
