import Mathlib

/-! TWIN T3 (must FAIL to compile): the well factor with the denominator cubed. The true identity is
(1/(1+Phi) - 1)^2 = Phi^2/(1+Phi)^2; the cubed denominator is false (Phi = -1/2 gives 1 vs 2). -/

namespace QW4A1

theorem wellFactor_cubed (Phi : ℝ) (hP : 1 + Phi ≠ 0) :
    (1 / (1 + Phi) - 1) ^ 2 = Phi ^ 2 / (1 + Phi) ^ 3 := by
  field_simp
  ring

end QW4A1
