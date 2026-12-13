/-
TWIN T2 (QW7D_K12) — MUST FAIL TO COMPILE. The audit's finding inverted: claiming the record's
symmetriser IS the identity, i.e. H_red = diag(1/k1, 1/k2) = 1 at the record's numbers. At the record's
S* magnitudes it is diag(1, 8), so the claim is false (and `Hrec_ne_one` proves the negation).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
import QW7D_K12

namespace QW7D

theorem twin_Hrec_is_one : Hrec = (1 : Matrix (Fin 2) (Fin 2) ℚ) := by
  rw [Hrec_value]
  norm_num

end QW7D
