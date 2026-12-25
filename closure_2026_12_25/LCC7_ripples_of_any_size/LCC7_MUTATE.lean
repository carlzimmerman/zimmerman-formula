import LCC7_Main
/-! Must NOT compile: the true proofs offered for the altered statements, one target's proof offered for another, and a proof with a hole. -/
namespace LCC7
example : F1 := f0
example : F2 := f0
example : F3 := s7
example : F4 := s7
example : F5 := s7
example : S5 := s6
theorem hole : S5 := sorry
end LCC7
#print axioms LCC7.hole
