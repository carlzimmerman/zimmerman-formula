import QW5ShortTimeType

/-!
# Twin T4 — the moving-surface law with the RELATIVE-MOTION TERM DROPPED (must FAIL)

Lane QW5_SHORTTIME. `surface_law_algebra` (QW5_CHAIN5) is
`Q_tau + Q_u Udot = 4 pi U^2 N (Udot - V)`; dropping `- V` is the mutation. With `Q_u = 4 pi U^2 N = 1`,
`V = 1`, `Udot = 2` and `Q_tau = -1` (transport), the true law gives `1 = 1` and the dropped-term
reading gives `1 = 2`.
-/

namespace QW5ShortTime

theorem twin_surface_no_relative_motion : (-1 : ℝ) + 1 * 2 = 1 * 2 := by
  norm_num

end QW5ShortTime

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
