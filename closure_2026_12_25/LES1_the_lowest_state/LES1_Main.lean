import LES1_Body
import LES1_False
import LES1_Some
/-! LES1: everything proved, with the axioms each proof uses. -/
namespace LES1
theorem all : L1 ∧ L2 ∧ L3 ∧ L4 ∧ L5 ∧ L6 ∧ L7 := ⟨l1, l2, l3, l4, l5, l6, l7⟩
theorem all_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 := ⟨not_f1, not_f2, not_f3, not_f4⟩
end LES1
#print axioms LES1.l1
#print axioms LES1.l2
#print axioms LES1.l3
#print axioms LES1.l4
#print axioms LES1.l5
#print axioms LES1.l6
#print axioms LES1.l7
#print axioms LES1.not_f1
#print axioms LES1.not_f2
#print axioms LES1.not_f3
#print axioms LES1.not_f4
#print axioms LES1.some_move
#print axioms LES1.all
#print axioms LES1.all_false
