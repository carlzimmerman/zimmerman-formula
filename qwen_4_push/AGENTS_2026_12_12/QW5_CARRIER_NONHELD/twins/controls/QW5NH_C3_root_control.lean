import Mathlib.Data.Real.Basic

/-! CONTROL (the twin with its mutation undone; must COMPILE): for q2 = 1 the order-x^0 balance
eta^2/(q4-c4) != 0 has no root, so no C^2 regular solution exists. -/
namespace QW5CarrierNonheldControl3

theorem origin_root_control {eta q4 c4 : ℝ} (heta : eta ≠ 0) (h : q4 ≠ c4) :
    eta ^ 2 / (q4 - c4) ≠ 0 := by
  have hnum : eta ^ 2 ≠ 0 := pow_ne_zero 2 heta
  exact div_ne_zero hnum (sub_ne_zero.mpr h)

end QW5CarrierNonheldControl3

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
