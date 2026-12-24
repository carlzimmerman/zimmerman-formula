import LCC5_False
/-! Must NOT compile: the true proofs offered for the altered statements, and a proof with a hole. -/
namespace LCC5
example : F1 := w1
example : F2 := w1
example : F3 := w1
example : F4 := w1
example : F5 := w3.2
example : W1 := w4
theorem hole : W1 := sorry
end LCC5
#print axioms LCC5.hole
