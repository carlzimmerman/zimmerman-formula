import LCC12_Main
/-! Must NOT compile: the true proofs offered for the altered statements, proofs offered for another target, and a proof with a hole. -/
namespace LCC12
example : F1 := e10
example : F2 := e2.2
example : F3 := e5
example : F4 := e7
example : F5 := e10
example : E2 := e3
example : E5 := e4
example : E7 := e8
example : E9 := e10
example : E10 := e9
example : E11 := e10
example : E12 := e13
example : E13 := e12
example : E14 := e9
theorem hole : E9 := sorry
end LCC12
#print axioms LCC12.hole
