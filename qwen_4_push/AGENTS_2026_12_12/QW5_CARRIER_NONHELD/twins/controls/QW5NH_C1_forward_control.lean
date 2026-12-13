import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! CONTROL (the twin with its mutation undone; must COMPILE): the correct non-held forward law
Q = C + x^2 p with p = (Q-C)/x^2. -/
namespace QW5CarrierNonheldControl1

theorem forward_control {Q C x : ℝ} (hx : x ≠ 0) :
    C + x ^ 2 * ((Q - C) / x ^ 2) = Q := by
  field_simp
  ring

end QW5CarrierNonheldControl1

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
