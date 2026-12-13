/-
TWIN T5 (QW7D_K12) — MUST FAIL TO COMPILE. The (D1) instantiation at k2 = 0 instead of the record's
k2 = 1/8. `symmetriser_exists_of_pos` needs `0 < k2`; at k2 = 0 the second slot of diag(1/k1, 1/k2)
vanishes (`QW7D.k2_zero_not_posDef`).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
import QW7D_K12

namespace QW7D

theorem twin_symmetriser_at_k2_zero : SymmetriserExists :=
  symmetriser_exists_of_pos 1 0 (by norm_num) (by norm_num)

end QW7D
