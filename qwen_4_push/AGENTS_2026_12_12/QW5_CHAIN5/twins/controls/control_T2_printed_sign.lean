import QW5Chain5Core

/-! CONTROL T2 (must COMPILE): twin T2 with the mutation undone -- the refined `-2` form, which is
exactly `refined_constraint_holds_zeropolarization`. -/

namespace QW5Chain5

theorem control_refined_holds {A B eta u : ℝ} (hB : B ≠ 0) (hu : u ≠ 0) :
    deriv (deriv (fun v : ℝ => A + B * v ^ 3)) u - 2 * deriv (fun v : ℝ => A + B * v ^ 3) u / u
      = -eta ^ 2 * ((A + B * u ^ 3) - (A + B * u ^ 3))
          / (1 - |((A + B * u ^ 3) - (A + B * u ^ 3)) / u ^ 2|) :=
  refined_constraint_holds_zeropolarization A B eta u hu

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
