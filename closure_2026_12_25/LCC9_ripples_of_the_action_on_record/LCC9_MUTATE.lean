import LCC9_Main
/-! Must NOT compile: the true proofs offered for the altered statements and for Q7 as frozen, proofs offered for another target, and a proof with a hole. -/
open Set
namespace LCC9
example : F1 := q3
example : F4 := q7s
example : Q7 := q7s
example : Q6 := q3
example : Q4 := q6
example : F2 := q8
theorem hole : Q3 := sorry
end LCC9
#print axioms LCC9.hole
