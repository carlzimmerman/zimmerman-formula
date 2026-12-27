import LCC18_More
/-! Must NOT compile: true proofs offered for altered statements or for another target, proofs that leave out a condition, and a proof with a hole. -/
namespace LCC18
open LCC13 LCC15
example : F1 := h2
example : F2 := h2
example : F3 := h1
example : F4 := h4
example : F5 := h1
example : F6 := h1
example : F7 := h4
example : H1 := h2
example : H2 := h1
example : H3 := h4
example : H4 := h3
example : H5 := h6
example : H1 := (lcc15_again h1 h2 h6).1
example : H2 := (lcc15_again h1 h2 h6).2
example : H1 := fun k w K J A B t S S' oJ cJ ht hA hK _ thr M M' F F' L pc W => h1 k w K J A B t S S' oJ cJ ht hA hK hK thr M M' F F' L pc W
example : H1 := fun k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F _ L pc W => h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F L pc W
example : H1 := fun k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc _ => h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' F F' L pc pc
example : H1 := fun k w K J A B t S S' oJ _ ht hA hK hC thr M M' F F' L pc W => h1 k w K J A B t S S' oJ oJ ht hA hK hC thr M M' F F' L pc W
example : H4 := fun k w K J A t c S oJ cJ ht hA hK M F g => h4 k w K J A t c S oJ cJ ht hA hK M F fun e he => ⟨(g e he).1, (g e he).1⟩
example : ¬ F1 := f2_false
example : ¬ F2 := f1_false
example : ¬ F6 := f5_false
theorem hole : H1 := sorry
end LCC18
#print axioms LCC18.hole
