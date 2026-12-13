/-
QW6_MASTER_CERT twin T7_drop_pos — must FAIL to compile.

`exists_two_roots` claimed WITHOUT its `0 < Lam` hypothesis, with `linarith` asked to supply
it for an arbitrary real. Content failure.
-/

import MasterGravityCert

noncomputable section
set_option linter.unusedVariables false
namespace QW6MCTwinT7
universe u

theorem roots_without_pos (M Lam : ℝ) (hM : 0 < M) (h9 : 9 * Lam * M ^ 2 < 1) :
    ∃ rh rc, 2 * M < rh ∧ rh < 3 * M ∧ 3 * M < rc ∧ rc < 3 / Real.sqrt Lam ∧
      QW5B7L.fL M Lam rh = 0 ∧ QW5B7L.fL M Lam rc = 0 := by
  exact QW5B7L.exists_two_roots hM (by linarith) h9

end QW6MCTwinT7

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
