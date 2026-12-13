/-
CONTROL C1 (QW7D_K12) — MUST COMPILE. The record's own instantiation: SymmetriserExists discharged at
k1 = 1, k2 = 1/8 (the record's printed S3 numbers) with H_red = diag(1, 8) != I, and H_red G_red = -I.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
import QW7D_K12

namespace QW7D

theorem control_record_discharge : SymmetriserExists ∧ Hrec ≠ (1 : Matrix (Fin 2) (Fin 2) ℚ) ∧
    Hrec * Grec = -1 ∧ k1Rec = 1 ∧ k2Rec = 1 / 8 :=
  ⟨symmetriser_record, Hrec_ne_one, Hrec_mul_Grec, k1Rec_value, k2Rec_value⟩

end QW7D
