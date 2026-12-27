import LCC13_Proof
/-! Must NOT compile: true proofs offered for altered statements or for another target, a proof that leaves out a condition, and a proof with a hole. -/
namespace LCC13
example : F1 := g2
example : F2 := g2
example : F3 := g2
example : G1 := g2
example : G2 := g1
example : G3 := g4
example : G4 := g3
example : G4 := g2
example : G2 := fun k w K J A t lo hi d C S S' oJ ht hA hK M M' s p R _ => ⟨g1 k w K J A t lo hi d C S S' oJ ht hA hK M M' s p R, g1 k w K J A t lo hi d C S S' oJ ht hA hK M M' s p R⟩
example : G1 := fun k w K J A t lo hi d C S S' oJ ht hA hK M M' s _ R => g1 k w K J A t lo hi d C S S' oJ ht hA hK M M' s R R
example : G5 := g6
example : G6 := g2
example : F4 := g6
example : F6 := g7
theorem hole : G2 := sorry
end LCC13
#print axioms LCC13.hole
