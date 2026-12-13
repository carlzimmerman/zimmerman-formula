import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-! TWIN (must FAIL to compile): the non-held forward law with the polarization sign flipped.
The correct law is Q = C + x^2 p with p = (Q-C)/x^2; this twin claims Q = C - x^2 p. -/
namespace QW5CarrierNonheldTwin1

theorem forward_sign_bad {Q C x : ℝ} (hx : x ≠ 0) :
    Q = C - x ^ 2 * ((Q - C) / x ^ 2) := by
  field_simp
  ring

end QW5CarrierNonheldTwin1

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
