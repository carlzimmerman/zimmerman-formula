import LCC8_Main
/-! Must NOT compile: the true proofs offered for the altered statements, two proofs offered for another target, and a proof with a hole. -/
namespace LCC8
example : F2 := v7 0
example : F3 := v8 0
example : F4 := fun g kap h1 h2 h3 h4 => (v3 g kap h1 h2 h3 h4).1
example : F5 := v5
example : V5 := LCC2.u7
example : V8 := v7
theorem hole : V5 := sorry
end LCC8
#print axioms LCC8.hole
