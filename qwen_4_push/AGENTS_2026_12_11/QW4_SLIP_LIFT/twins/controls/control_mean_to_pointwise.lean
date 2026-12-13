import QW4LIFT_Lift

/-! Control for twin T1 (must COMPILE). Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The mutation undone: the mean does NOT imply the pointwise value, exactly as the lane's `mean_not_pointwise`
proves. -/

noncomputable section
namespace QW4LIFT

theorem control_mean_to_pointwise :
    ∃ g : ℝ → ℝ, Continuous g ∧ (∫ x in (0 : ℝ)..1, g x = 0) ∧ ∃ x ∈ Set.Ioo (0 : ℝ) 1, g x ≠ 0 :=
  mean_not_pointwise

end QW4LIFT
