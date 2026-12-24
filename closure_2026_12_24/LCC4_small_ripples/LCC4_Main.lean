import LCC4_False
namespace LCC4
open LCC1 LCC2

/-- the six targets as frozen in LCC4_Statement.lean -/
theorem all_targets : R1 ∧ R2 ∧ R3 ∧ R4 ∧ R5 ∧ R6 := ⟨r1, r2, r3, r4, r5, r6⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC4

#print axioms LCC4.r1
#print axioms LCC4.r2
#print axioms LCC4.r3
#print axioms LCC4.r4
#print axioms LCC4.r5
#print axioms LCC4.r6
#print axioms LCC4.not_f1
#print axioms LCC4.not_f2
#print axioms LCC4.not_f3
#print axioms LCC4.not_f4
#print axioms LCC4.not_f5
#print axioms LCC4.all_targets
#print axioms LCC4.altered_false
