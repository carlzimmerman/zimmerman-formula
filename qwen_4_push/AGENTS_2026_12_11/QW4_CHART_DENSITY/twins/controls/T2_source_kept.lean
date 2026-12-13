import QW4CD_Sources

/-!
# Control for T2 — MUST COMPILE

Lane QW4_CHART_DENSITY, wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word.

The mutation undone: the gamma term is NOT dropped; its first-order shift is -96/35 at the planted jet.
-/

namespace QW4CD

/-- the gamma-free control value: the first-order residual is SLP1's E1 = 2 r (psi1 - phi1) - Lam r^2. -/
theorem t2_control_zero : E1src 1 0 1 (3 / 5) 0 0 0 3 (-(2 / 7)) = -(6 / 5) := by
  unfold E1src
  norm_num

/-- the honest control: the gamma term shifts the first-order residual by -96/35, not 0. -/
theorem t2_control_shift :
    E1src 1 0 1 (3 / 5) 0 0 (1 / 2) 3 (-(2 / 7)) - E1src 1 0 1 (3 / 5) 0 0 0 3 (-(2 / 7)) = -(96 / 35) := by
  unfold E1src
  norm_num

end QW4CD

/-! qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word. -/
