import DRV1.MassShift
open DRV1.MS
-- MUTATE M1 (predicted FAIL): the window theorem without m2 < mu lambda_1
example {V H : Type} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [CompleteSpace V]
    [NormedAddCommGroup H] [InnerProductSpace ℝ H] {Φ : V → ℝ} (hc : Continuous Φ) {μ c0 : ℝ}
    (hΦ : MidSC Φ μ) (hgrow : ∀ a, μ / 2 * ‖a‖ ^ 2 - c0 ≤ Φ a)
    (T : V →L[ℝ] H) {lam : ℝ} (hlam : 0 < lam) (hP : ∀ a, ‖T a‖ ^ 2 ≤ lam⁻¹ * ‖a‖ ^ 2)
    {m2 : ℝ} (hm : 0 ≤ m2) (l : V →L[ℝ] ℝ) :
    ∃! u, ∀ b, Esh Φ T m2 l u ≤ Esh Φ T m2 l b :=
  shifted_existsUnique hc hΦ hgrow T hlam hP hm (by assumption) l
