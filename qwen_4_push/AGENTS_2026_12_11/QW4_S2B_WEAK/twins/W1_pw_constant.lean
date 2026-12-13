import QW4S2B_PW

/-!
# W1 — the frozen twin: Poincare-Wirtinger with the constant `(b-a)` instead of `(b-a)^2`.

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). Information only; adopts nothing;
changes no gate word. This twin must FAIL to compile: the mutant statement is numerically false
(qw4s2b_math.py: u = x on [0,24] gives LHS 1152 > RHS 576), so it cannot be derived from the
proved theorem. The control file states the true constant and compiles.
-/

open MeasureTheory Set Filter Topology

namespace QW4.S2bWeak

/-- W1 mutant: the square on `(b-a)` is dropped. -/
theorem pw1d_explicit_w1 {u : ℝ → ℝ} (hu : ContDiff ℝ 1 u) {a b : ℝ} (hab : a < b) :
    ∫ x in a..b, (u x - (∫ y in a..b, u y) / (b - a)) ^ 2 ≤
      (b - a) * ∫ x in a..b, (deriv u x) ^ 2 := by
  exact pw1d_explicit hu hab

end QW4.S2bWeak

/- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
