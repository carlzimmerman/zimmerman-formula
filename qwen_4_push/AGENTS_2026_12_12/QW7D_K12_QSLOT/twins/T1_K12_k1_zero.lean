/-
TWIN T1 (QW7D_K12) — MUST FAIL TO COMPILE. The (D1) instantiation at k1 = 0 instead of the record's
k1 = 1. `symmetriser_exists_of_pos` needs `0 < k1`; at k1 = 0 the reduced symmetriser diag(1/0, 8) is
not positive definite (`QW7D.k1_zero_not_posDef`). A twin that compiles means the criteria were wrong.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
import QW7D_K12

namespace QW7D

theorem twin_symmetriser_at_zero : SymmetriserExists :=
  symmetriser_exists_of_pos 0 (1 / 8) (by norm_num) (by norm_num)

end QW7D
