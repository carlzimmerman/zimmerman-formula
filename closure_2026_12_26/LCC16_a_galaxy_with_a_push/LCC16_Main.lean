import LCC16_S6
import LCC16_Keep
import LCC16_Same
import LCC16_False
/-! LCC16: all targets proved, both altered statements proved false, and what the proofs rest on. -/
namespace LCC16
theorem all : S1 ∧ S2 ∧ S3 ∧ S4 ∧ S5 ∧ S6 := ⟨s1, s2, s3, s4, s5, s6⟩
theorem none_of : ¬F1 ∧ ¬F2 := ⟨f1, f2⟩
end LCC16
#print axioms LCC16.s1
#print axioms LCC16.s2
#print axioms LCC16.s3
#print axioms LCC16.s4
#print axioms LCC16.s5
#print axioms LCC16.s6
#print axioms LCC16.f1
#print axioms LCC16.f2
#print axioms LCC16.all
#print axioms LCC16.none_of
