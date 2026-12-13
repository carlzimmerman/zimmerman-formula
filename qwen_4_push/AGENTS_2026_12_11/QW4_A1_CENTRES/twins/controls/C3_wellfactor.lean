import Mathlib

/-! CONTROL C3 (must COMPILE): T3's statement with the mutation undone — the genuine well factor. -/

namespace QW4A1

theorem wellFactor_control (Phi : ℝ) (hP : 1 + Phi ≠ 0) :
    (1 / (1 + Phi) - 1) ^ 2 = Phi ^ 2 / (1 + Phi) ^ 2 := by
  field_simp
  ring

end QW4A1
