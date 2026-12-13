import QW4CD_Sources

/-!
# Twin T2 — MUST FAIL TO COMPILE

Lane QW4_CHART_DENSITY, wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The mutation: a restored term dropped silently. The twin claims the gamma-restored first-order radial residual
equals the gamma-free one at a jet where gam F'(0) = 3/2 != 0 and Phi'' + 2 Phi'/r = 32/35 != 0. The shift is
-96/35 != 0 (`E1src_planted_gam`), so the claim is false and `norm_num` must fail here. It does.
-/

namespace QW4CD

/-- T2 (must fail): the gamma term dropped from the first-order radial equation. -/
theorem t2_gamma_dropped :
    E1src 1 0 1 (3 / 5) 0 0 (1 / 2) 3 (-(2 / 7)) = E1src 1 0 1 (3 / 5) 0 0 0 3 (-(2 / 7)) := by
  norm_num [E1src]

end QW4CD

/-! qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word. -/
