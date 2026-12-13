import QW5Chain5Core

/-! CONTROL T1 (must COMPILE): twin T1 with the mutation undone -- the real transport formula. -/

namespace QW5Chain5

theorem control_transport_sign {Qt Qu V : ℝ} (hQu : Qu ≠ 0) (h : Qt + V * Qu = 0) :
    V = -Qt / Qu :=
  velocity_of_transport hQu h

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
