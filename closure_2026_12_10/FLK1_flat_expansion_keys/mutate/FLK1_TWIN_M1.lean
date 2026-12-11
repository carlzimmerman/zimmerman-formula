import FLK1

/-! FLK1 MUTATE twin.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
This file must FAIL to compile, on the planted claim (the import succeeds). -/

open FLK1 Set

/-- M1 (planted): F1 without the hypothesis m a < m theta_1, attempted from F1 itself -/
theorem M1_no_rise (m m1 m2 : ℝ → ℝ) (hm : ∀ x, HasDerivAt m (m1 x) x)
    (hm1 : ∀ x, HasDerivAt m1 (m2 x) x) {a θ1 : ℝ} (h0 : m1 a = 0) (ha : a < θ1) :
    ∃ θc, a < θc ∧ θc < θ1 ∧ 0 < m2 θc :=
  convex_point m m1 m2 hm hm1 h0 ha (by linarith)
