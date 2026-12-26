import LCC8_False
import LCC8_Path
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
namespace LCC8

/-- the nine targets as frozen in LCC8_Statement.lean -/
theorem all_targets : V1 ∧ V2 ∧ V3 ∧ V4 ∧ V5 ∧ V6 ∧ V7 ∧ V8 ∧ V9 := ⟨v1, v2, v3, v4, v5, v6, v7, v8, v9⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC8

#print axioms LCC8.v1
#print axioms LCC8.v2
#print axioms LCC8.v3
#print axioms LCC8.v4
#print axioms LCC8.v5
#print axioms LCC8.v6
#print axioms LCC8.v7
#print axioms LCC8.v8
#print axioms LCC8.v9
#print axioms LCC8.not_f1
#print axioms LCC8.not_f2
#print axioms LCC8.not_f3
#print axioms LCC8.not_f4
#print axioms LCC8.not_f5
#print axioms LCC8.all_targets
#print axioms LCC8.altered_false
