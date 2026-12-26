import OWH15_Main
/-! Wrong on purpose: five proofs offered to statements they do not prove, each must be refused, and one hole that must be seen. -/
namespace OWH15
example : F1 := u1
example : H1 := v3
example : H2 := v6
example : ¬ V5 := v5
example : U4 := v4
theorem hole : V3 := by sorry
end OWH15
#print axioms OWH15.hole
