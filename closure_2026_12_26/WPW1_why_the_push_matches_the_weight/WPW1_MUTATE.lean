import WPW1_Main
/-! Must NOT compile: true proofs offered for the altered statements and for other targets, the match alone offered as the law, and a proof with a hole. -/
open Set Filter Topology
namespace WPW1
open NCC1
example : X1 := w2
example : X2 := w6
example : X3 := w9
example : X4 := r1.2.1
example : X5 := w10
example : W4 := w1
example : W5 := w7
example : R4 := r3
example (Q : ℝ → ℝ) (h : Tendsto (fun s => Q s / s) (𝓝[>] 0) (𝓝 1)) : ∃ a0 > 0, Law 1 a0 Q := h
theorem gap : W4 := sorry
end WPW1
#print axioms WPW1.gap
