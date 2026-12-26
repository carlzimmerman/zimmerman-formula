import OWH16_Main
/-! Wrong on purpose: seven proofs offered to statements they do not prove, each must be refused, and one hole that must be seen. -/
namespace OWH16
example : F1 := w3
example : F2 := w3
example : F3 := w2
example : ¬ W7 := w7
example : W5 := w6
example : G1 := a3
example : G2 := a2
theorem hole : W2 := by sorry
end OWH16
#print axioms OWH16.hole
