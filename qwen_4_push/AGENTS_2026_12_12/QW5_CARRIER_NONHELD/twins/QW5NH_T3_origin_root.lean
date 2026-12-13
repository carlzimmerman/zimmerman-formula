import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp

/-! TWIN (must FAIL to compile): the q2 = 1 order-x^0 balance claimed to have a root.
The correct statement is eta^2/(q4-c4) != 0; this twin claims it is zero. -/
namespace QW5CarrierNonheldTwin3

theorem origin_root_bad {eta q4 c4 : ℝ} (heta : eta ≠ 0) (h : q4 ≠ c4) :
    eta ^ 2 / (q4 - c4) = 0 := by
  have hnum : eta ^ 2 ≠ 0 := pow_ne_zero 2 heta
  field_simp
  exact absurd rfl hnum

end QW5CarrierNonheldTwin3

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
