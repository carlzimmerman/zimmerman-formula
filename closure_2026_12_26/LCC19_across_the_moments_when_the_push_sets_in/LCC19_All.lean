import LCC19_Proof
import LCC19_Moment
import LCC19_Wider
/-! LCC19, all in one place: every target of LCC19_Statement by name, every altered statement false, and what each proof rests on (Lean's own three axioms: propext, Classical.choice, Quot.sound; nothing else, no `sorry`).
X1, X2: LCC19_p18Course. X3: LCC19_p18Wave2. X4: LCC19_p18Still. X7: LCC19_Acts. X8: LCC19_More. X9: LCC19_One. X10: LCC19_Moment. X0, X5, X6, F1 to F7: LCC19_Proof. F8: LCC19_Wider. -/
namespace LCC19
theorem all : X0 ∧ X1 ∧ X2 ∧ X3 ∧ X4 ∧ X5 ∧ X6 ∧ X7 ∧ X8 ∧ X9 ∧ X10 := ⟨x0, h1, h2, h3, h4, h5, h6, x7, x8, x9, x10⟩
theorem none : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ F4 ∧ ¬ F5 ∧ ¬ F6 ∧ ¬ F7 ∧ ¬ F8 := ⟨f1_false, f2_false, f3_false, f4_false, f5_false, f6_false, f7_false, f8_false⟩
end LCC19
#print axioms LCC19.x0
#print axioms LCC19.h1
#print axioms LCC19.h2
#print axioms LCC19.h3
#print axioms LCC19.h4
#print axioms LCC19.h5
#print axioms LCC19.h6
#print axioms LCC19.x7
#print axioms LCC19.x8
#print axioms LCC19.x9
#print axioms LCC19.x10
#print axioms LCC19.f1_false
#print axioms LCC19.f2_false
#print axioms LCC19.f3_false
#print axioms LCC19.f4_false
#print axioms LCC19.f5_false
#print axioms LCC19.f6_false
#print axioms LCC19.f7_false
#print axioms LCC19.f8_false
#print axioms LCC19.all
#print axioms LCC19.none
