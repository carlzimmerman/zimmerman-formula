import QW4_SphAction

/-!
QW4_MOVING_ACTION control for twin T3: the SAME file with the inner-flux mutation undone
(the centre term J0 kept explicit). It MUST compile; it is discharged by citing the
certified boundary algebra directly.
-/

namespace QW4Control3
open QW4

theorem control3_inner_flux_kept (M R Rdot nR vR nE vE eps : ℝ) (hM : M ≠ 0) :
    (4 * Real.pi * R ^ 2 * nR / M * Rdot - 4 * Real.pi * R ^ 2 * nR * vR / M
        + 4 * Real.pi * eps ^ 2 * nE * vE / M)
      - 4 * Real.pi * R ^ 2 * nR * (Rdot - vR) / M
      = 4 * Real.pi * eps ^ 2 * nE * vE / M :=
  surface_law_boundary_algebra M R Rdot nR vR nE vE eps hM

end QW4Control3

/-!
qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
-/
