import QW5ShortTimePicard

/-! Control for twin T3: the same inequality with the mutation undone (`L = 1`).
Expected: COMPILES. -/

namespace QW5ShortTime

theorem control_picard_no_lipschitz :
    ‖Real.sqrt |(1 : ℝ)| - Real.sqrt |(0 : ℝ)|‖ ≤ (1 : ℝ) * ‖(1 : ℝ) - 0‖ := by
  norm_num

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
