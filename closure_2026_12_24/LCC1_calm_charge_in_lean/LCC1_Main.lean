import LCC1_False
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
namespace LCC1

/-- the twelve targets as frozen in LCC1_Statement.lean -/
theorem all_targets : T1 ∧ T2 ∧ T3 ∧ T4 ∧ T5 ∧ T6 ∧ T7 ∧ T8 ∧ T9 ∧ T10 ∧ T11 ∧ T12 :=
  ⟨Par.t1, Par.t2, Par.t3, t4, Par.t5, t6, t7, t8, t9, t10, t11, t12⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC1

#print axioms LCC1.Par.t1
#print axioms LCC1.Par.t2
#print axioms LCC1.Par.t3
#print axioms LCC1.t4
#print axioms LCC1.Par.t5
#print axioms LCC1.t6
#print axioms LCC1.t7
#print axioms LCC1.t8
#print axioms LCC1.t9
#print axioms LCC1.t10
#print axioms LCC1.t11
#print axioms LCC1.t12
#print axioms LCC1.not_f1
#print axioms LCC1.not_f2
#print axioms LCC1.not_f3
#print axioms LCC1.not_f4
#print axioms LCC1.not_f5
#print axioms LCC1.all_targets
#print axioms LCC1.altered_false
