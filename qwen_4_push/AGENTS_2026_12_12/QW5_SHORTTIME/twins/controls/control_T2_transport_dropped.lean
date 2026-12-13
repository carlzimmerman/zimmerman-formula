import QW5ShortTimeType

/-! Control for twin T2: the same statement with the mutation undone (the true derivative `1`).
Expected: COMPILES. -/

namespace QW5ShortTime

theorem control_transport_dropped : HasDerivAt (fun s : ℝ => s) 1 0 := hasDerivAt_id 0

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
