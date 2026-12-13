import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! TWIN (must FAIL to compile): the sign of the origin coefficient c4 flipped.
For 0 < q2 < 1 the correct coefficient is c4 = -eta^2 q2/(4(1-q2)) < 0; this twin claims > 0. -/
namespace QW5CarrierNonheldTwin2

theorem c4_sign_bad {q2 eta : ℝ} (hq2 : 0 < q2) (hq2' : q2 < 1) (heta : eta ≠ 0) :
    0 < -eta ^ 2 * q2 / (4 * (1 - q2)) := by
  linarith [sq_nonneg eta]

end QW5CarrierNonheldTwin2

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
