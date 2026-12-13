import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
-- TWIN (must FAIL on content): the origin cusp coefficient with eta^2 in place of eta^2/2.
-- The lane's theorem is a = eta^2/2; the radial equation gives -2a = -eta^2, so a = eta^2 is false.
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
namespace QW5CarrierDynT3
theorem leading_coeff_wrong {a eta u T : ℝ} (hu : 0 < u) (hT : T = 1)
    (h : 2 * a - 2 * (2 * a * u) / u = -eta ^ 2 * T) : a = eta ^ 2 := by
  have hu' : u ≠ 0 := ne_of_gt hu
  field_simp at h
  nlinarith
end QW5CarrierDynT3
