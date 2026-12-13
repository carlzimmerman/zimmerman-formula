import QW5HS_HealthScreen
import Mathlib.Tactic

/-! C4 — control for T4: the twin with its mutation undone. The sub-luminal clause is NOT free: on the
healthy domain `c_s^2 <= 1` exactly when `alpha >= eps/(1+2 eps)` (the lane's L17 `subluminal_iff`).
Must COMPILE. -/

noncomputable section

namespace CtrlC4subluminal

open QW5HS

theorem control_subluminal_criterion (eps alpha : ℝ)
    (h : 0 < alpha ∧ alpha < 2 ∧ (0 < eps ∨ eps < -2/3)) :
    cs2 eps alpha ≤ 1 ↔ eps / (1 + 2 * eps) ≤ alpha :=
  subluminal_iff eps alpha h

end CtrlC4subluminal
