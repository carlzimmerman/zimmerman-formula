import LCC3_False
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
namespace LCC3

/-- the seven targets as frozen in LCC3_Statement.lean -/
theorem all_targets : X1 ∧ X2 ∧ X3 ∧ X4 ∧ X5 ∧ X6 ∧ X7 := ⟨x1, x2, x3, x4, x5, x6, x7⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC3

#print axioms LCC3.x1
#print axioms LCC3.x2
#print axioms LCC3.x3
#print axioms LCC3.x4
#print axioms LCC3.x5
#print axioms LCC3.x6
#print axioms LCC3.x7
#print axioms LCC3.not_f1
#print axioms LCC3.not_f2
#print axioms LCC3.not_f3
#print axioms LCC3.not_f4
#print axioms LCC3.not_f5
#print axioms LCC3.all_targets
#print axioms LCC3.altered_false
