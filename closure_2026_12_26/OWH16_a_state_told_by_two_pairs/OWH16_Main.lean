import OWH16_One
import OWH16_Count
import OWH16_Pairs
import OWH16_Push
/-! Everything in one place, against the frozen statements, with the axioms each proof rests on. -/
namespace OWH16

/-- the seven targets of the first set, as frozen in OWH16_Statement.lean -/
theorem targets : W1 ∧ W2 ∧ W3 ∧ W4 ∧ W5 ∧ W6 ∧ W7 := ⟨w1, w2, w3, w4, w5, w6, w7⟩

/-- the four of the second set, as frozen in OWH16_Statement_2.lean -/
theorem targets2 : A1 ∧ A2 ∧ A3 ∧ A4 := ⟨a1, a2, a3, a4⟩

/-- the altered statements are false -/
theorem altered_false : ¬ F1 ∧ ¬ F2 ∧ ¬ F3 ∧ ¬ G1 ∧ ¬ G2 := ⟨f1, f2, f3, g1, g2⟩
end OWH16

#print axioms OWH16.w1
#print axioms OWH16.w2
#print axioms OWH16.w3
#print axioms OWH16.w4
#print axioms OWH16.w5
#print axioms OWH16.w6
#print axioms OWH16.w7
#print axioms OWH16.a1
#print axioms OWH16.a2
#print axioms OWH16.a3
#print axioms OWH16.a4
#print axioms OWH16.f1
#print axioms OWH16.f2
#print axioms OWH16.f3
#print axioms OWH16.g1
#print axioms OWH16.g2
#print axioms OWH16.targets
#print axioms OWH16.targets2
#print axioms OWH16.altered_false
