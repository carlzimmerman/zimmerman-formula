import LCC11_Main
/-! Must NOT compile: the true proofs offered for the altered statements, proofs offered for another target, and a proof with a hole. -/
namespace LCC11
example : F1 := s4
example : F2 := s4
example : F4 := s5
example : F5 := s5
example : S2 := s3
example : S3 := s2
example : S4 := s5
example : S6 := s1
theorem hole : S2 := sorry
end LCC11
#print axioms LCC11.hole
