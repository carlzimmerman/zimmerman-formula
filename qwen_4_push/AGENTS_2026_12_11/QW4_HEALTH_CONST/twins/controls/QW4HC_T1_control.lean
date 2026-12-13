import QW4HC_HealthConst

/-!
CONTROL C-1 of MUTATE T-1 (frozen FROZEN_CRITERIA.md §5): the same conclusion under the
record's STRICT hypotheses, taken from DRV1.scalar_healthy. Must compile.
Carl's decision wave 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.
-/

theorem QW4HC_T1_control (eps alpha : ℝ) (he : 0 < eps) (ha : 0 < alpha) (ha2 : alpha < 2) :
    0 < (8 + 12 * eps) / eps ∧ 0 < 4 * (2 - alpha) / alpha ∧
    0 < eps * (2 - alpha) / (alpha * (2 + 3 * eps)) := by
  obtain ⟨hA, hB, -, hC⟩ := DRV1.scalar_healthy eps alpha he ha ha2
  exact ⟨hA, hB, hC⟩

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
-- adopts nothing; changes no gate word.
