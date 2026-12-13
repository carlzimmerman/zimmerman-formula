import QW5HS_HealthScreen
import Mathlib.Tactic

/-! C2 — control for T2: the twin with its mutation undone. Health gives the DICHOTOMY
`0 < eps or eps < -2/3` (the lane's L15), never `0 < eps` alone. Must COMPILE. -/

noncomputable section

namespace CtrlC2dichotomy

open QW5HS

theorem control_eps_dichotomy (eps alpha : ℝ) (he : eps ≠ 0) (ha : alpha ≠ 0)
    (h : 0 < Akin eps ∧ 0 < Bgrad alpha) : 0 < eps ∨ eps < -2/3 :=
  (A_pos_iff eps he).mp h.1

end CtrlC2dichotomy
