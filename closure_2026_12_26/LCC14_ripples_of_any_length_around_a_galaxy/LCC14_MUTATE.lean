import LCC14_Main
/-! Must NOT compile: the true proofs offered for the altered statements, proofs offered for another target, and a proof with a hole. -/
namespace LCC14
example : F1 := s6
example : F2 := s6
example : F3 := s4
example : F4 := s4
example : F5 := s4
example : S1 := s2
example : S3 := s5
example : S4 := s5
example : S5 := s3
example : S6 := s7
theorem hole : S4 := sorry
end LCC14
#print axioms LCC14.hole
