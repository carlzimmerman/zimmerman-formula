import LCC15_Proof
/-! Must NOT compile: true proofs offered for altered statements or for another target, proofs that leave out a condition, and a proof with a hole. -/
namespace LCC15
example : F1 := h1
example : F2 := h1
example : F3 := h1
example : F4 := h2
example : F5 := h2
example : H1 := h2
example : H2 := h1
example : H3 := h2
example : H1 := fun k w K J A B t S S' oJ cJ ht hA hK _ thr M M' F F' L pc W => h1 k w K J A B t S S' oJ cJ ht hA hK hK thr M M' F F' L pc W
example : H1 := fun k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F _ L pc W => h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F L pc W
example : H1 := fun k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc _ => h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc pc
example : H1 := fun k w K J A B t S S' oJ _ ht hA hK hC thr M M' F F' L pc W => h1 k w K J A B t S S' oJ oJ ht hA hK hC thr M M' F F' L pc W
example : ¬ F1 := f2_false
example : ¬ F5 := f4_false
theorem hole : H1 := sorry
end LCC15
#print axioms LCC15.hole
