import QW4HC_HealthConst

/-!
CONTROL C-3 of MUTATE T-3 (frozen FROZEN_CRITERIA.md §5): `DRV1.reduced_scalar` WITH its record
hypotheses, instantiated at eps = 1 (so eps ≠ 0 is discharged by norm_num, k ≠ 0 and r ≠ 0 stay
as hypotheses). Must compile.
Carl's decision wave 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.
-/

theorem QW4HC_T3_control (k om r : ℝ) (hk : k ≠ 0) (hr : r ≠ 0) :
    DRV1.km1M 1 k om r 2 2 - DRV1.km1M 1 k om r 0 2 ^ 2 / DRV1.km1M 1 k om r 0 0
      - DRV1.km1M 1 k om r 1 2 ^ 2 / DRV1.km1M 1 k om r 1 1
    = (8 + 12 * (1:ℝ)) / (1:ℝ) * om ^ 2 - 4 * (2 - r * (1:ℝ)) / (r * (1:ℝ)) * k ^ 2 :=
  DRV1.reduced_scalar 1 k om r hk (by norm_num) hr

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
-- adopts nothing; changes no gate word.
