import NCC1_Main
/-! Must NOT compile: true proofs offered for the altered statements and for other targets, the law of galaxies without the premise it needs, and a proof with a hole. -/
open Set Filter Topology
namespace NCC1
example : A1 := g3
example : A2 := g2
example : A3 := g3
example : G3 := g2
example : G8 := g7
example : G4 := g6
example (G : ℝ) (Q : ℝ → ℝ) (R : ℝ) (B : Body) (h : Galaxy G Q R B) : ∀ r ∈ Ioo 0 R, B.v r ^ 2 = r * B.A r * B.pull r := h.einstein
theorem hole : G3 := sorry
end NCC1
#print axioms NCC1.hole
