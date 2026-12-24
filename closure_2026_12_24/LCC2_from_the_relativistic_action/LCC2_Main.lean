import LCC2_False
import LCC2_Extra
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
namespace LCC2

/-- the eight targets as frozen in LCC2_Statement.lean -/
theorem all_targets : U1 ∧ U2 ∧ U3 ∧ U4 ∧ U5 ∧ U6 ∧ U7 ∧ U8 := ⟨u1, u2, u3, u4, u5, u6, u7, u8⟩

/-- the five altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 := ⟨not_f1, not_f2, not_f3, not_f4, not_f5⟩
end LCC2

#print axioms LCC2.u1
#print axioms LCC2.u2
#print axioms LCC2.u3
#print axioms LCC2.u4
#print axioms LCC2.u5
#print axioms LCC2.u6
#print axioms LCC2.u7
#print axioms LCC2.u8
#print axioms LCC2.not_f1
#print axioms LCC2.not_f2
#print axioms LCC2.not_f3
#print axioms LCC2.not_f4
#print axioms LCC2.not_f5
#print axioms LCC2.all_targets
#print axioms LCC2.altered_false
#print axioms LCC2.hilbert_rest
#print axioms LCC2.kap_mu_drops
