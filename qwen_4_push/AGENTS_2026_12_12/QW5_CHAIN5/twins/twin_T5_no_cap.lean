import QW5Chain5Cert

/-! TWIN T5 (must FAIL on content): the certificate composition with the cap `|p| < 1` dropped.
`certificate_at_tau` consumes the cap (H2b) to pass `Bridge.spherical`'s `|p s| < 1`; without it the
application must fail. Control: controls/control_T5_no_cap.lean (the cap supplied). -/

namespace QW5Chain5

open Set

theorem twin_no_cap
    {x eta b T q f : ℝ} {Q C : ℝ → ℝ → ℝ} {τ : ℝ}
    (hx : 0 < x) (hbx : b = eta * x)
    (hC : ContDiff ℝ 2 (C τ))
    (hconstraint : ∀ u ∈ Icc (24 / 25 * x) x,
      deriv (deriv (C τ)) u - 2 * deriv (C τ) u / u
        = -eta ^ 2 * (Q τ u - C τ u) / (1 - |(Q τ u - C τ u) / u ^ 2|))
    (h4a : ∀ s ∈ J, q ≤ Q τ (x * (1 - s)))
    (h4b : AntitoneOn (Cs C x τ) J)
    (h4c : 0 ≤ C τ (x * (1 - 1 / 25)))
    (hQ0 : Q τ x = T - 1)
    (hb : 200 ≤ b) (hx112 : 112 ≤ x) (ht : 119 ≤ T) (hq : q ≤ 120)
    (hgap : T - 1 - q ≤ 104 / 100)
    (h6 : (1 - f) * T * (1 - |(Q τ x - C τ x) / x ^ 2|)
      = (Q τ x - C τ x) / x ^ 2 * x ^ 2) :
    99 / 100 ≤ f :=
  certificate_at_tau hx hbx hC hconstraint h4a h4b h4c hQ0 hb hx112 ht hq hgap h6

end QW5Chain5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
-/
