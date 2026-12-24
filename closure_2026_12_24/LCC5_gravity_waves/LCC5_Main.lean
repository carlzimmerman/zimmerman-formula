import LCC5_W2
import LCC5_False
namespace LCC5

/-- the five targets as frozen in LCC5_Statement.lean -/
theorem all_targets : W1 ∧ W2 ∧ W3 ∧ W4 ∧ W5 := ⟨w1, w2, w3, w4, w5⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC5

#print axioms LCC5.w1
#print axioms LCC5.w2
#print axioms LCC5.w3
#print axioms LCC5.w4
#print axioms LCC5.w5
#print axioms LCC5.not_f1
#print axioms LCC5.not_f2
#print axioms LCC5.not_f3
#print axioms LCC5.not_f4
#print axioms LCC5.not_f5
#print axioms LCC5.all_targets
#print axioms LCC5.altered_false
