import LCC21_F1
import LCC21_W2
import LCC21_W3
/-! ALL THE FROZEN TARGETS OF LCC21, and all its altered statements refuted. -/
namespace LCC21
theorem all : W1 ∧ W2 ∧ W3 := ⟨w1, w2, w3⟩
theorem none : ¬F1 ∧ ¬F2 ∧ ¬F3 := ⟨not_f1, not_f2, not_f3⟩
end LCC21
#print axioms LCC21.all
#print axioms LCC21.none
