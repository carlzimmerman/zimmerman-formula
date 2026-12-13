import QW4HC_HealthConst

/-!
MUTATE T-3 (frozen FROZEN_CRITERIA.md §5): the constraint-elimination identity of
`DRV1.reduced_scalar` asserted UNIVERSALLY, without its hypotheses k ≠ 0, eps ≠ 0, r ≠ 0.
At eps = 0 the two sides totalise to 4k^2 - 12 omega^2 versus 0 (witness (eps,k,omega,r) =
(0,1,0,1): 4 versus 0, K3), so the universal claim is FALSE and the proof attempt must error
inside THIS file: the record theorem cannot be applied without the three nonzero proofs.
Control: twins/controls/QW4HC_T3_control.lean (the record theorem with its hypotheses at
eps = 1).
Carl's decision wave 2026-12-11. Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.
-/

theorem QW4HC_T3_elimination_at_zero (eps k om r : ℝ) :
    DRV1.km1M eps k om r 2 2 - DRV1.km1M eps k om r 0 2 ^ 2 / DRV1.km1M eps k om r 0 0
      - DRV1.km1M eps k om r 1 2 ^ 2 / DRV1.km1M eps k om r 1 1
    = (8 + 12 * eps) / eps * om ^ 2 - 4 * (2 - r * eps) / (r * eps) * k ^ 2 := by
  exact DRV1.reduced_scalar eps k om r (by positivity) (by positivity) (by positivity)

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
-- adopts nothing; changes no gate word.
