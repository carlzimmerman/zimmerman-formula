import QW4HC_HealthConst

/-!
MUTATE T-1 (frozen FROZEN_CRITERIA.md §5): the health conclusion claimed under NON-STRICT
hypotheses (0 ≤ eps, 0 ≤ alpha, alpha ≤ 2) instead of the record's STRICT ones. The widened
set contains (0, 0), where A, B and c_s^2 all totalise to 0 (C-A), so the statement is FALSE
and the proof attempt must error inside THIS file.
Control: twins/controls/QW4HC_T1_control.lean (strict hypotheses, via DRV1.scalar_healthy).
Carl's decision wave 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.
-/

theorem QW4HC_T1_widened_range (eps alpha : ℝ) (he : 0 ≤ eps) (ha : 0 ≤ alpha) (ha2 : alpha ≤ 2) :
    0 < (8 + 12 * eps) / eps ∧ 0 < 4 * (2 - alpha) / alpha ∧
    0 < eps * (2 - alpha) / (alpha * (2 + 3 * eps)) := by
  refine ⟨by positivity, by positivity, by positivity⟩

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
-- adopts nothing; changes no gate word.
