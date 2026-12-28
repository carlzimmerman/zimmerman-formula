import LCC22_Targets
/-! THE FROZEN STATEMENTS, each closed by its proof, and what the proofs rest on. -/
namespace LCC22
theorem W1_holds : W1 := w1_holds
theorem W2_holds : W2 := w2_holds
theorem F1_false : ¬ F1 := f1_false
theorem F2_false : ¬ F2 := f2_false
end LCC22
#print axioms LCC22.W1_holds
#print axioms LCC22.W2_holds
#print axioms LCC22.F1_false
#print axioms LCC22.F2_false
