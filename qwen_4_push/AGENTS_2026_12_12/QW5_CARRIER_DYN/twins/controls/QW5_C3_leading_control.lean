import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
-- CONTROL for QW5_T3 (mutation undone): the correct origin coefficient a = eta^2/2.
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
namespace QW5CarrierDynC3
theorem leading_control {a eta u T : ℝ} (hu : 0 < u) (hT : T = 1)
    (h : 2 * a - 2 * (2 * a * u) / u = -eta ^ 2 * T) : a = eta ^ 2 / 2 := by
  have hu' : u ≠ 0 := ne_of_gt hu
  field_simp at h
  nlinarith
end QW5CarrierDynC3
