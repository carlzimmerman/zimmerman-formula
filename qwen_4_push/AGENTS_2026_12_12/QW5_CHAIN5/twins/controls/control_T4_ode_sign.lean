import QW5Chain5Moving

/-! CONTROL T4 (must COMPILE): twin T4 with the mutation undone -- the real `B' = -3 alpha B`. -/

namespace QW5Chain5

open Set

theorem control_ode_sign (B0 : ℝ) (hB0 : 0 < B0) :
    ∃ eps : ℝ, 0 < eps ∧ ∃ α B : ℝ → ℝ, α 0 = 0 ∧ B 0 = B0 ∧
      (∀ τ ∈ Ico 0 eps, HasDerivAt α (-(α τ ^ 2 + B τ)) τ) ∧
      (∀ τ ∈ Ico 0 eps, HasDerivAt B (-3 * α τ * B τ) τ) :=
  exists_cubic_solution B0 hB0

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
