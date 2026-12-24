import LCC3_False
/-! Must NOT compile: the true proofs offered for the altered statements, and a proof with a hole. -/
namespace LCC3
example : F1 := x4
example : F2 := x4
example : F3 := x5.1
example : F4 := fun k w M m f h1 h2 h3 => (x6 k w M m f h1 h2 h3).2
example : F5 := x7
example : X4 := x6
theorem hole : X4 := sorry
end LCC3
#print axioms LCC3.hole
