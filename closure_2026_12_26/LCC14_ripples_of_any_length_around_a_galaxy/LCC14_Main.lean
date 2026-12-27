import LCC14_S1
import LCC14_One
import LCC14_Same
import LCC14_False
/-! LCC14: everything that was frozen, in one place. -/
namespace LCC14
theorem all : S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6 ∧ S7 := ⟨s1, s2, s3, s4, s5, s6, s7⟩
theorem none_of : ¬F1 ∧ ¬F2 ∧ ¬F3 ∧ ¬F4 ∧ ¬F5 := ⟨f1, f2, f3, f4, f5⟩
end LCC14
#print axioms LCC14.s1
#print axioms LCC14.s2
#print axioms LCC14.s3
#print axioms LCC14.s4
#print axioms LCC14.s5
#print axioms LCC14.s6
#print axioms LCC14.s7
#print axioms LCC14.f1
#print axioms LCC14.f2
#print axioms LCC14.f3
#print axioms LCC14.f4
#print axioms LCC14.f5
#print axioms LCC14.all
#print axioms LCC14.none_of
