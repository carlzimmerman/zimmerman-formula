import LCC17_Main
import LCC16_S1
/-! Must NOT compile: the true proofs offered for the altered statements, proofs offered for another target, LCC16's own galaxy offered for the wave, and a proof with a hole. -/
namespace LCC17
example : F1 := S1_true
example : F2 := S1_true
example : F3 := S2_true
example : S1 := S2_true
example : S2 := S1_true
example : S1 := LCC16.s1
example : S2 := LCC16.s1
example : ¬F1 := F2_false
example : ¬F2 := F3_false
example : ¬F3 := F1_false
theorem hole : S1 := sorry
end LCC17
#print axioms LCC17.hole
