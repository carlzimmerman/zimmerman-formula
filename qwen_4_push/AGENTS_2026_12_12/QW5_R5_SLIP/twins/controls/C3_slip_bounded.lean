/-
QW5_R5_SLIP · twins/controls/C3_slip_bounded.lean — CONTROL, must COMPILE.
T3 with the mutation undone: the record's radial equation bounds the slip by the de Sitter value.
-/
import QW5R5

noncomputable section
open Real

namespace QW5R5

theorem control3_slip_bounded (Lam mu n a r rr Q : ℝ)
    (hLam : 0 ≤ Lam) (hrr : 0 ≤ rr) (hr : 0 < r) (hQ : 0 < 1 + Q)
    (hE : 1 - Q ^ 2 = Lam * rr ^ 2 - mu ^ 2 * rr ^ 2 * (1 / n - 1) ^ 2)
    (hclock : 0 ≤ mu ^ 2 * rr ^ 2 * (1 / n - 1) ^ 2) :
    (1 - Q) / r ≤ Lam * rr ^ 2 / (r * (1 + Q)) :=
  slip_le_dSitter Lam mu n a r rr Q hLam hrr hr hQ hE hclock

end QW5R5

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
