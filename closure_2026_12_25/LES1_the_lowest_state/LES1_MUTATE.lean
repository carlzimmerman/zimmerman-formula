import LES1_Main
/-! Must NOT compile: true proofs offered for the altered statements, one target's proof offered for another, and a proof with a hole. -/
namespace LES1
example : F1 := l1
example : F3 := l1
example : F4 := l3
example : L4 := l3
example : L5 := l3
example : ¬ F1 := not_f3
theorem hole : L3 := sorry
end LES1
#print axioms LES1.hole
