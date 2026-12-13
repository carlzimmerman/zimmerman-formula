import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! CONTROL (the twin with its mutation undone; must COMPILE): for 0 < q2 < 1 the origin
coefficient c4 = -eta^2 q2/(4(1-q2)) is NEGATIVE, so the carrier density is negative near the
origin. -/
namespace QW5CarrierNonheldControl2

theorem c4_sign_control {q2 eta : ℝ} (hq2 : 0 < q2) (hq2' : q2 < 1) (heta : eta ≠ 0) :
    -eta ^ 2 * q2 / (4 * (1 - q2)) < 0 := by
  have hnum : -eta ^ 2 * q2 < 0 := by
    have : 0 < eta ^ 2 := by positivity
    nlinarith
  have hden : 0 < 4 * (1 - q2) := by linarith
  exact div_neg_of_neg_of_pos hnum hden

end QW5CarrierNonheldControl2

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
