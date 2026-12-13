import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/- QW5_CARRIER_STATIONARY Lean twin LT2: the main file's `origin_flux` with `3 c₃` mutated to `4 c₃`
   on the right-hand side.  The identity is false, so this must NOT compile.
   qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
set_option autoImplicit false

theorem origin_flux_wrong (u c3 c5 c6 c7 : ℝ) (hu : u ≠ 0) :
    (3 * c3 * u ^ 2 + 5 * c5 * u ^ 4 + 6 * c6 * u ^ 5 + 7 * c7 * u ^ 6) / u ^ 2
      = 4 * c3 + 5 * c5 * u ^ 2 + 6 * c6 * u ^ 3 + 7 * c7 * u ^ 4 := by
  field_simp
  ring
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
