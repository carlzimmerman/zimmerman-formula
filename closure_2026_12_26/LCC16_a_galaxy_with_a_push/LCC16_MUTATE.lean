import LCC16_Main
/-! Must NOT compile: the true proofs offered for the altered statements, proofs offered for another target, LCC14's own theorems offered for the wider ones, and a proof with a hole. -/
namespace LCC16
example : F1 := s4
example : F2 := s5
example : S1 := s2
example : S2 := s3
example : S3 := s4
example : S4 := s5
example : S5 := s3
example : S6 := s2
example : S3 := LCC14.s3
example : S4 := LCC14.s4
example : S5 := LCC14.s5
theorem hole : S1 := sorry
end LCC16
#print axioms LCC16.hole
