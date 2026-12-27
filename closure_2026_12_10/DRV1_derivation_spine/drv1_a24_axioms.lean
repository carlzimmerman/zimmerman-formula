import GRD1_Main
import GRD1_Boxes
import DRV1.Variational
import SOB1.Link
import SOB1.Flux

/-! DRV1 A24, check V2: GRD1's theorems for form B's own coefficient, and the axioms of every declaration that the patch or the row names.
Compiled by `drv1_a24_checks.py build` against GRD1's modules built from source. -/
noncomputable section
open MeasureTheory Real
namespace DRV1.A24
variable {G a0 : ℝ}

/-- K.Df w = mu(|w| / a0) w / (4 pi G) with mu x = x / (1 + x): the equation div (K.Df g) = rho of GRD1 is div (mu(|g| / a0) g) = 4 pi G rho -/
theorem flux_formB {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] (hG : 0 < G) (ha : 0 < a0) (w : E) :
    (SOB1.Box.formBCoef hG ha).Df w = (1 / (4 * π * G) * DRV1.muB (‖w‖ / a0)) • w := by
  have hκ : 2 * (SOB1.Box.formBCoef hG ha).c / (SOB1.Box.formBCoef hG ha).a0 ^ 2 = 1 / (4 * π * G) := by
    simp only [SOB1.Box.formBCoef]; field_simp; ring
  unfold SOB1.Coef.Df
  rw [hκ, (SOB1.Box.formBCoef hG ha).norm_scale]
  rfl

theorem solver_formB (hG : 0 < G) (ha : 0 < a0) : GRD1.SolverGoesToLaw (SOB1.Box.formBCoef hG ha) := GRD1.solverGoesToLaw _
theorem gamma_formB (hG : 0 < G) (ha : 0 < a0) : GRD1.GammaToLaw (SOB1.Box.formBCoef hG ha) := GRD1.gammaToLaw _
theorem space_formB (hG : 0 < G) (ha : 0 < a0) : GRD1.SolutionInSpace (SOB1.Box.formBCoef hG ha) := GRD1.solutionInSpace _
theorem boxes_formB (hG : 0 < G) (ha : 0 < a0) : GRD1.BoxLatticeGoesToLaw (SOB1.Box.formBCoef hG ha) := GRD1.boxLatticeGoesToLaw _
example (hG : 0 < G) (ha : 0 < a0) := GRD1.solver_as_run (SOB1.Box.formBCoef hG ha)

end DRV1.A24

#print axioms GRD1.solverGoesToLaw
#print axioms GRD1.gammaToLaw
#print axioms GRD1.solver_as_run
#print axioms GRD1.solutionInSpace
#print axioms GRD1.boxLatticeGoesToLaw
#print axioms GRD1.solverGoesToLawL2
#print axioms GRD1.gammaToLawL2
#print axioms GRD1.solutionInSpaceL2
#print axioms GRD1.latticeSolution
#print axioms GRD1.gaussMassL2
#print axioms GRD1.m1_false
#print axioms GRD1.m2_false
#print axioms GRD1.m4_false
#print axioms GRD1.m4b_false
#print axioms SOB1.Box.aqual_existsUnique
#print axioms DRV1.VAR.variational_lattice_existsUnique
#print axioms DRV1.A24.flux_formB
#print axioms DRV1.A24.solver_formB
#print axioms DRV1.A24.gamma_formB
#print axioms DRV1.A24.space_formB
#print axioms DRV1.A24.boxes_formB
