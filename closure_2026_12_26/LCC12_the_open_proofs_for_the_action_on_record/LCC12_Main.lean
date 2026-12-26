import LCC12_Clock
import LCC12_Grow
import LCC12_Else
import LCC12_False1
import LCC12_False2
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
namespace LCC12

/-- all fourteen targets as frozen in LCC12_Statement.lean -/
theorem targets : (E1 ∧ E2 ∧ E3 ∧ E4 ∧ E5 ∧ E6) ∧ (E7 ∧ E8) ∧ E9 ∧ E10 ∧ E11 ∧ E12 ∧ E13 ∧ E14 := ⟨⟨e1, e2, e3, e4, e5, e6⟩, ⟨e7, e8⟩, e9, e10, e11, e12, e13, e14⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC12

#print axioms LCC12.e1
#print axioms LCC12.e2
#print axioms LCC12.e3
#print axioms LCC12.e4
#print axioms LCC12.e5
#print axioms LCC12.e6
#print axioms LCC12.e7
#print axioms LCC12.e8
#print axioms LCC12.e9
#print axioms LCC12.e10
#print axioms LCC12.e11
#print axioms LCC12.e12
#print axioms LCC12.e13
#print axioms LCC12.e14
#print axioms LCC12.not_f1
#print axioms LCC12.not_f2
#print axioms LCC12.not_f3
#print axioms LCC12.not_f4
#print axioms LCC12.not_f5
#print axioms LCC12.targets
#print axioms LCC12.altered_false
