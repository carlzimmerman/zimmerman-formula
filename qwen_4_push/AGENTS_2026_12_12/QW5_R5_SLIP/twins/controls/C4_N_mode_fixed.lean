/-
QW5_R5_SLIP · twins/controls/C4_N_mode_fixed.lean — CONTROL, must COMPILE.
T4 with the mutation undone: the N slot sees the constant mode with the coefficient 2 mu^2 r^2 K.
-/
import QW5R5

noncomputable section
open Real

namespace QW5R5

theorem control4_constant_mode_fixed (mu r K : ℝ) (hm : mu ≠ 0) (hr : r ≠ 0) (hK : K ≠ 0) :
    2 * mu ^ 2 * r ^ 2 * K ≠ 0 :=
  N_const_mode_ne mu r K hm hr hK

end QW5R5

/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word. -/
