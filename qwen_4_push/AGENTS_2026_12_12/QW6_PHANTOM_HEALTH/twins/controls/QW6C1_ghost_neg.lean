import QW6PhantomHealth

/-! Control for TWIN T1 (must COMPILE): the true statement at a concrete point of the ghost band. -/

namespace QW6

theorem control_cs2_neg_at_ghost_point : cs2 (-1 / 10) 1 < 0 := by
  norm_num [cs2]

end QW6

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
