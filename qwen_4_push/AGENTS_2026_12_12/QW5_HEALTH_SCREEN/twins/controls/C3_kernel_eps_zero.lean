import QW5HS_HealthScreen
import Mathlib.Tactic

/-! C3 — control for T3: the twin with its mutation undone. At eps = 0 — and only there — the vector
(-omega, k, 0) annihilates every row (the lane's L4 `zero_mode_eps_zero`). Must COMPILE. -/

noncomputable section

namespace CtrlC3kernel

open DRV1 QW5HS

theorem control_kernel_eps_zero (k om r : ℝ) :
    (∑ j : Fin 3, km1M (0 : ℝ) k om r 0 j * kerVec om k j = 0) ∧
    (∑ j : Fin 3, km1M (0 : ℝ) k om r 1 j * kerVec om k j = 0) ∧
    (∑ j : Fin 3, km1M (0 : ℝ) k om r 2 j * kerVec om k j = 0) :=
  zero_mode_eps_zero r k om

end CtrlC3kernel
