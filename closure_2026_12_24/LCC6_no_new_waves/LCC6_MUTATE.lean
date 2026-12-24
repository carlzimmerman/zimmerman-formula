import LCC6_False
import LCC6_N5
/-! Must NOT compile: the true proofs offered for the altered statements, and a proof with a hole. -/
namespace LCC6
example : F1 := n3
example : F2 := n2
example : F3 := n3
example : F4 := n4
example : F5 := n3
example : N3 := n4
theorem hole : N3 := sorry
end LCC6
#print axioms LCC6.hole
