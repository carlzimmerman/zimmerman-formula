import QW4LIFT_Order

/-! Control for twin T4 (must COMPILE). Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The mutation undone: the law flux's first-order coefficient is `2 r^2 Phi'` (`law_n1_first`). -/

noncomputable section
namespace QW4LIFT

theorem control_law_flux (a0 r φ1 : ℝ) (ha0 : a0 ≠ 0) :
    (2 * r ^ 2 * φ1 * (1 - (0 : ℝ) * 0)
        / ((1 + (0 : ℝ) * 0) * (1 + |(0 : ℝ)| * |φ1| / (a0 * (1 + (0 : ℝ) * 0) * (1 - (0 : ℝ) * 0)))))
      = 2 * r ^ 2 * φ1 :=
  law_n1_first a0 r φ1 ha0

end QW4LIFT
