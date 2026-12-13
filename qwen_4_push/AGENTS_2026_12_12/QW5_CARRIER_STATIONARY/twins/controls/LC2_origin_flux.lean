import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp

/- QW5_CARRIER_STATIONARY Lean control LC2: LT2 with the mutation undone — the main file's `origin_flux`.
   Must COMPILE.
   qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
set_option autoImplicit false

theorem origin_flux {u c3 c5 c6 c7 : ℝ} (hu : u ≠ 0) :
    (3 * c3 * u ^ 2 + 5 * c5 * u ^ 4 + 6 * c6 * u ^ 5 + 7 * c7 * u ^ 6) / u ^ 2
      = 3 * c3 + 5 * c5 * u ^ 2 + 6 * c6 * u ^ 3 + 7 * c7 * u ^ 4 := by
  field_simp
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
