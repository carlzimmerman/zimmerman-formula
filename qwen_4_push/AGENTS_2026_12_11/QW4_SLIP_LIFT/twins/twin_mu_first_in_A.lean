import QW4LIFT_Order

/-! Twin T3 (must FAIL). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

MUTATION: the mass sector's N-slot first-order coefficient `2 mu^2 r^2 Phi` is transplanted into the A slot,
where the sector is order 2 (`mu_orders`) and the first-order coefficient is zero. This must fail on content.
-/

noncomputable section
namespace QW4LIFT

theorem twin_mu_first_in_A {mu Φ r : ℝ} (hmu : mu ≠ 0) (hΦ : Φ ≠ 0) (hr : r ≠ 0) :
    mu ^ 2 * 2 * r ^ 2 * Φ = 0 := by
  have h1 : 0 < mu ^ 2 := by positivity
  have h2 : 0 < r ^ 2 := by positivity
  have h3 : 0 < mu ^ 2 * r ^ 2 * Φ ^ 2 := by
    have : 0 < Φ ^ 2 := by positivity
    positivity
  -- MUTATION: the product is claimed zero although every factor is non-zero
  nlinarith [h3]

end QW4LIFT
