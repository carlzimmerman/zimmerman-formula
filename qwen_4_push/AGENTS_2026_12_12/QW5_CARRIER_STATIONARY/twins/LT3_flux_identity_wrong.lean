import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/- QW5_CARRIER_STATIONARY Lean twin LT3: the main file's `flux_identity` with the `2 c₁` term mutated to
   `3 c₁`.  The identity is false, so this must NOT compile.
   qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
set_option autoImplicit false

theorem flux_identity_wrong {u eta c1 c2 : ℝ} (hu : u ≠ 0) (he : eta ≠ 0) :
    (c2 - 2 * c1 / u) / (eta ^ 2 * u ^ 2)
      = c2 / (eta ^ 2 * u ^ 2) - 3 * c1 / (eta ^ 2 * u ^ 3) := by
  have h : eta ^ 2 * u ^ 2 ≠ 0 := mul_ne_zero (pow_ne_zero 2 he) (pow_ne_zero 2 hu)
  field_simp
  ring
-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
