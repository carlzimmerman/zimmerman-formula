import QW4LIFT_Order

/-! Control for twin T3 (must COMPILE). Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The mutation undone: the mass sector's contribution to the A slot is order 2 — the exact factorisation below
carries `eps^2`, so the A-slot first-order coefficient is zero (not `2 mu^2 r^2 Phi`). -/

noncomputable section
namespace QW4LIFT

theorem control_mu_A (mu φ ψ r ε : ℝ) (h : 1 + ε * φ ≠ 0) :
    pDmu_a mu (1 + ε * φ) (1 - ε * ψ) (r * (1 - ε * ψ))
      = ε ^ 2 * (mu ^ 2 * r ^ 2 * φ ^ 2 * (1 - ε * ψ) ^ 2 / (1 + ε * φ)) := by
  simp only [pDmu_a]
  field_simp
  ring

end QW4LIFT
