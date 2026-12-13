import QW4LIFT_Lift

/-! Control for twin T2 (must COMPILE). Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The mutation undone: with the non-vanishing of the time factor kept, the product vanishes only if the other
factor does. -/

noncomputable section
namespace QW4LIFT

theorem control_time_factor (A X : ℝ) (hA : A ≠ 0) (h : A * X = 0) : X = 0 :=
  (mul_eq_zero.mp h).resolve_left hA

end QW4LIFT
