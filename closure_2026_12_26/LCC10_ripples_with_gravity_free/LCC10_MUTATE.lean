import LCC10_Main
/-! Must NOT compile: the true proofs offered for the altered statements, proofs offered for another target, and a proof with a hole. -/
namespace LCC10
example : F1 := s5
example : F2 := s6
example : F4 := s5
example : F5 := s4
example : S2 := s3
example : S4 := s6
example : S7 := s1
example : F6 := s8
theorem hole : S2 := sorry
end LCC10
#print axioms LCC10.hole
