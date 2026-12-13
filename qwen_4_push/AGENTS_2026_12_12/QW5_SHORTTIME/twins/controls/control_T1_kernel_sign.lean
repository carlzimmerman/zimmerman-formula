import QW5ShortTimeGreen

/-! Control for twin T1: the same statement with the mutation undone (the refined kernel sign).
Expected: COMPILES. -/

namespace QW5ShortTime

theorem control_kernel_sign : greenKernel 2 1 = 7 / 3 := by
  norm_num [greenKernel]

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
