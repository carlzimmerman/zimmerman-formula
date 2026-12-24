import LCC1_False
/-! Must NOT compile: the true proofs offered for the altered statements, and a proof with a hole. Seven errors or warnings are expected, one per line. -/
namespace LCC1
example : F1 := t4
example : F2 := t4
example : F3 := t7
example : F4 := t8
example : F5 := t9
example : T3 := t4
theorem hole : T7 := sorry
end LCC1
#print axioms LCC1.hole
