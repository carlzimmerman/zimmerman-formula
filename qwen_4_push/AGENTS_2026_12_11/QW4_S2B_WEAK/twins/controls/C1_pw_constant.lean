import QW4S2B_PW

/-!
# C1 control — the true Poincare-Wirtinger constant `(b-a)^2`.

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only; adopts nothing;
changes no gate word. This control must COMPILE: it is the twin W1 with the mutation undone.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

theorem pw1d_explicit_control {u : ℝ → ℝ} (hu : ContDiff ℝ 1 u) {a b : ℝ} (hab : a < b) :
    ∫ x in a..b, (u x - (∫ y in a..b, u y) / (b - a)) ^ 2 ≤
      (b - a) ^ 2 * ∫ x in a..b, (deriv u x) ^ 2 :=
  pw1d_explicit hu hab

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
