/-
QW5_R5_SLIP · twins/controls/C1_slip_fixed.lean — CONTROL, must COMPILE.
T1 with the mutation undone: the second-order coefficient carries S2' with coefficient exactly 2r, so
two configurations with the same first-order data and E2 = 0 have the same slip derivative.
-/
import QW5R5

noncomputable section
open Real

namespace QW5R5

theorem control1_slip_fixed (Lam mu r p1 p1p q1 q1p s s' : ℝ) (hr : r ≠ 0)
    (h : E2cf Lam mu r p1 p1p q1 q1p 0 s = 0) (h' : E2cf Lam mu r p1 p1p q1 q1p 0 s' = 0) :
    s = s' :=
  E2_determined Lam mu r p1 p1p q1 q1p s s' hr h h'

end QW5R5

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
