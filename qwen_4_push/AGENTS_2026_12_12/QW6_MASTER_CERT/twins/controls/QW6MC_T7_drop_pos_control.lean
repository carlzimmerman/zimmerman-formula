/-
QW6_MASTER_CERT twin T7_drop_pos_control — must FAIL to compile.

Control of TWIN T7: the same statement with `0 < Lam` present and used. It must COMPILE.
-/

import MasterGravityCert

noncomputable section
set_option linter.unusedVariables false
namespace QW6MCTwinT7C
universe u

theorem roots_with_pos (M Lam : ℝ) (hM : 0 < M) (hL : 0 < Lam) (h9 : 9 * Lam * M ^ 2 < 1) :
    ∃ rh rc, 2 * M < rh ∧ rh < 3 * M ∧ 3 * M < rc ∧ rc < 3 / Real.sqrt Lam ∧
      QW5B7L.fL M Lam rh = 0 ∧ QW5B7L.fL M Lam rc = 0 ∧
      ∀ r, 0 < r → QW5B7L.fL M Lam r = 0 → r = rh ∨ r = rc := by
  exact QW5B7L.exists_two_roots hM hL h9

end QW6MCTwinT7C

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
