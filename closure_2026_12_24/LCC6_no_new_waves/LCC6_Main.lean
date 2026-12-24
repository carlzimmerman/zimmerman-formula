import LCC6_N1
import LCC6_N2
import LCC6_N3
import LCC6_N4
import LCC6_N5
import LCC6_False
namespace LCC6

/-- the five targets as frozen in LCC6_Statement.lean -/
theorem all_targets : N1 ∧ N2 ∧ N3 ∧ N4 ∧ N5 := ⟨n1, n2, n3, n4, n5⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC6

#print axioms LCC6.n1
#print axioms LCC6.n2
#print axioms LCC6.n3
#print axioms LCC6.n4
#print axioms LCC6.n5
#print axioms LCC6.not_f1
#print axioms LCC6.not_f2
#print axioms LCC6.not_f3
#print axioms LCC6.not_f4
#print axioms LCC6.not_f5
#print axioms LCC6.all_targets
#print axioms LCC6.altered_false
