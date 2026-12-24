import LCC4_False
/-! Must NOT compile: the true proofs offered for the altered statements, and a proof with a hole. -/
namespace LCC4
example : F1 := r2
example : F2 := r2
example : F3 := r2
example : F4 := r4
example : F5 := r5
example : R1 := r3
theorem hole : R1 := sorry
end LCC4
#print axioms LCC4.hole
