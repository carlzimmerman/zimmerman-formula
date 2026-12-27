import GRD1_A4
import GRD1_B5

/-! GRD1, target 3: the cube lattice on SOB1's boxes, in every dimension. -/
namespace GRD1
/-- TARGET 3, as frozen -/
theorem boxLatticeGoesToLaw (K : SOB1.Coef) : BoxLatticeGoesToLaw K := boxLattice_of_abstract K (abstractLimit K)
end GRD1
#print axioms GRD1.boxLatticeGoesToLaw
