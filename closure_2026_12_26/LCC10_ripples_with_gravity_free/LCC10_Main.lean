import LCC10_False
import LCC10_S7
import LCC10_Held
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
namespace LCC10

/-- all seven targets as frozen in LCC10_Statement.lean -/
theorem targets : S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6 ∧ S7 := ⟨s1, s2, s3, s4, s5, s6, s7⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨f1, f2, f3, f4, f5⟩

/-- the second set, as frozen in LCC10_StatementB.lean: matter that is held up by something -/
theorem held : S8 ∧ S9 ∧ ¬ F6 := ⟨s8, s9, f6⟩
end LCC10

#print axioms LCC10.s1
#print axioms LCC10.s2
#print axioms LCC10.s3
#print axioms LCC10.s4
#print axioms LCC10.s5
#print axioms LCC10.s6
#print axioms LCC10.s7
#print axioms LCC10.f1
#print axioms LCC10.f2
#print axioms LCC10.f3
#print axioms LCC10.f4
#print axioms LCC10.f5
#print axioms LCC10.targets
#print axioms LCC10.altered_false
#print axioms LCC10.s8
#print axioms LCC10.s9
#print axioms LCC10.f6
#print axioms LCC10.held
