import LCC23_Targets
/-! THE FROZEN STATEMENTS, each closed by its proof, and what the proofs rest on. -/
namespace LCC23
theorem W1_holds : W1 := w1_holds
theorem W2_holds : W2 := w2_holds
theorem F1_false : ¬ F1 := f1_false
theorem F2_false : ¬ F2 := f2_false
end LCC23
#print axioms LCC23.W1_holds
#print axioms LCC23.W2_holds
#print axioms LCC23.F1_false
#print axioms LCC23.F2_false
