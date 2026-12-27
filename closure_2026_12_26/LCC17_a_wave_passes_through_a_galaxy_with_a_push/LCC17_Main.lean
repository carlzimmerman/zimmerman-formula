import LCC17_Store
/-! LCC17: both targets proved, the three altered statements proved false, and what the proofs rest on. -/
namespace LCC17
theorem all : S1 ∧ S2 := ⟨S1_true, S2_true⟩
theorem none_of : ¬F1 ∧ ¬F2 ∧ ¬F3 := ⟨F1_false, F2_false, F3_false⟩
end LCC17
#print axioms LCC17.S1_true
#print axioms LCC17.S2_true
#print axioms LCC17.F1_false
#print axioms LCC17.F2_false
#print axioms LCC17.F3_false
#print axioms LCC17.all
#print axioms LCC17.none_of
#print axioms LCC17.summable
