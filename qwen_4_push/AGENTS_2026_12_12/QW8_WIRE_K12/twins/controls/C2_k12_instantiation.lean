/-
# QW8_WIRE_K12 — C2_k12_instantiation (CONTROL)

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_WIRE_K12`, qwen_4_push wave 2026-12-12.
Information only: this control adopts nothing and changes no gate word.

Frozen control G7: the twin T1 with its mutation undone — the K12 instantiation at the record's
OWN witnesses `k1Rec`, `k2Rec` — must COMPILE, and the witnesses must be the record's numbers:
`k1 = 1`, `k2 = 1/8`, `H = diag(1, 8)`, `H != I`, `H` positive definite there.
-/
import QW7D_K12
import QW8_Counts

noncomputable section

open Matrix

namespace CTRL8

theorem c2_symmetriser_record : QW7D.SymmetriserExists := QW7D.symmetriser_record

theorem c2_k1 : QW7D.k1Rec = 1 := QW7D.k1Rec_value

theorem c2_k2 : QW7D.k2Rec = 1 / 8 := QW7D.k2Rec_value

theorem c2_H : QW7D.Hrec = Matrix.diagonal ![(1 : ℚ), 8] := QW7D.Hrec_value

theorem c2_H_ne_one : QW7D.Hrec ≠ (1 : Matrix (Fin 2) (Fin 2) ℚ) := QW7D.Hrec_ne_one

theorem c2_H_posDef : ∀ x : Fin 2 → ℚ, x ≠ 0 → 0 < x ⬝ᵥ (QW7D.Hrec.mulVec x) :=
  QW7D.Hrec_posDef

end CTRL8

#print axioms CTRL8.c2_symmetriser_record
#print axioms CTRL8.c2_H
#print axioms CTRL8.c2_H_posDef

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
