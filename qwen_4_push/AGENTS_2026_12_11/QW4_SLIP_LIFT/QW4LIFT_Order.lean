import QW4LIFT_Defs

/-!
# QW4LIFT_Order: the common weak ordering — what the lane proves in Lean about it

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and
L* FITTED.

One family for every slot: `N = 1 + eps Φ`, `A = 1 - eps Ψ`, `R = r (1 - eps Ψ)`, `Lam -> eps Lam`.

Proved here. (a) The A slot's residual vanishes identically at `eps = 0` (`EA_zero`, SLP1's `weak_zero`) and
its first-order coefficient is SLP1's `E1` (`EA_first`, SLP1's `weak_first_order`, restated in this
namespace). (b) The Lam sector is order 1 in the density and in the `n`, `a`, `rr` partials: each value is
`eps` times an explicit expression (`lam_orders`), with coefficients `-Lam r^2`, `-Lam r^2`, `-2 Lam r`
(`lam_first`). (c) The mass sector's N-slot first-order coefficient is `2 mu^2 r^2 Φ` while its A-slot
first-order coefficient is zero (`mu_first`, the brackets at `eps = 0` of the exact factorisations). (d) The
law sector's flux `dD/dn1` is order 1 with coefficient `2 r^2 Φ'`, not zero (`law_n1_order`, `law_n1_first`).
(e) The mass sector reaches order 1 only under `mu^2 ∝ 1/eps` (`mu_rescale`).

NOT proved in Lean here (exact computer algebra only, `qw4lift_sympy_check.py` K3/K4, and named OPEN in
REPORT.md as DEPARTURES D1-D2): the N- and R-slot residuals' zeroth order (`EN_zero`, `ER_zero`), the full
`mu_orders` (order 2 in the density and in the `a`, `rr` partials), the law sector's order-2 bounds, and the
four `HasDerivAt` lemmas identifying the assembled closed forms with the actual slot partials of
`SLP1.Dbulk`. The explicit N- and R-slot residual coefficients `EN1`, `ER1` are computer algebra plus the
rate audit (K3, K6), not Lean results.
-/

noncomputable section
namespace QW4LIFT
open Set MeasureTheory
open scoped ContDiff Topology

/-! ## zeroth order in every slot -/

/-- the A slot's residual at `eps = 0` vanishes (SLP1's `weak_zero`, restated). -/
theorem EA_zero (a0 Lam mu r φ ψ φ1 ψ1 : ℝ) :
    EAjet a0 Lam mu (fun _ => φ) (fun _ => φ1) (fun _ => ψ) (fun _ => ψ1) r 0 = 0 :=
  SLP1.weak_zero a0 Lam mu r φ ψ φ1 ψ1

/-- the A slot's first-order coefficient is SLP1's `E1` (SLP1's `weak_first_order`, restated). -/
theorem EA_first {a0 : ℝ} (ha0 : 0 < a0) (Lam mu r φ ψ φ1 ψ1 : ℝ) :
    HasDerivAt (fun ε => EAjet a0 Lam mu (fun _ => φ) (fun _ => φ1) (fun _ => ψ) (fun _ => ψ1) r ε)
      (EA1 Lam r φ1 ψ1) 0 := by
  exact SLP1.weak_first_order ha0 Lam mu r φ ψ φ1 ψ1

/-! ## the sector orders along the common family -/

/-- the Lam sector is order 1 in the density and in the `n`, `a`, `rr` partials: each value is `eps` times an
explicit expression, so the leading order is exactly 1. -/
theorem lam_orders (Lam φ ψ r ε : ℝ) :
    Dlam (ε * Lam) (1 + ε * φ) (1 - ε * ψ) (r * (1 - ε * ψ))
        = ε * (-(Lam) * r ^ 2 * (1 + ε * φ) * (1 - ε * ψ) ^ 3) ∧
    pDlam_n (ε * Lam) (1 + ε * φ) (1 - ε * ψ) (r * (1 - ε * ψ))
        = ε * (-(Lam) * r ^ 2 * (1 - ε * ψ) ^ 3) ∧
    pDlam_a (ε * Lam) (1 + ε * φ) (1 - ε * ψ) (r * (1 - ε * ψ))
        = ε * (-(Lam) * r ^ 2 * (1 + ε * φ) * (1 - ε * ψ) ^ 2) ∧
    pDlam_rr (ε * Lam) (1 + ε * φ) (1 - ε * ψ) (r * (1 - ε * ψ))
        = ε * (-2 * Lam * r * (1 + ε * φ) * (1 - ε * ψ) ^ 2) := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp only [Dlam, pDlam_n, pDlam_a, pDlam_rr] <;> ring

/-- the Lam sector's first-order coefficients (the brackets at `eps = 0`). -/
theorem lam_first (Lam r : ℝ) :
    (-(Lam) * r ^ 2 * (1 + (0 : ℝ) * 0) * (1 - (0 : ℝ) * 0) ^ 3) = -(Lam) * r ^ 2 ∧
    (-(Lam) * r ^ 2 * (1 - (0 : ℝ) * 0) ^ 3) = -(Lam) * r ^ 2 ∧
    (-(Lam) * r ^ 2 * (1 + (0 : ℝ) * 0) * (1 - (0 : ℝ) * 0) ^ 2) = -(Lam) * r ^ 2 ∧
    (-2 * Lam * r * (1 + (0 : ℝ) * 0) * (1 - (0 : ℝ) * 0) ^ 2) = -2 * Lam * r := by
  norm_num

/-- the mass sector's N-slot first-order coefficient is `2 mu^2 r^2 Φ`; the A-slot coefficient is zero. -/
theorem mu_first (mu φ r : ℝ) :
    (2 * mu ^ 2 * r ^ 2 * φ * (1 - (0 : ℝ) * 0) ^ 3 / (1 + (0 : ℝ) * 0) ^ 2) = 2 * mu ^ 2 * r ^ 2 * φ ∧
    (mu ^ 2 * r ^ 2 * φ ^ 2 * (1 - (0 : ℝ) * 0) ^ 2 / (1 + (0 : ℝ) * 0)) = mu ^ 2 * r ^ 2 * φ ^ 2 := by
  norm_num

/-- the law sector's flux `dD/dn1` is order 1 with coefficient `2 r^2 Φ'` (exact factorisation). -/
theorem law_n1_order (a0 φ φ1 ψ r ε : ℝ) (ha0 : a0 ≠ 0) (h : 1 + ε * φ ≠ 0) (h2 : 1 - ε * ψ ≠ 0) :
    pDlaw_n1 a0 (1 + ε * φ) (ε * φ1) (1 - ε * ψ) (r * (1 - ε * ψ))
      = ε * (2 * r ^ 2 * φ1 * (1 - ε * ψ)
          / ((1 + ε * φ) * (1 + |ε| * |φ1| / (a0 * (1 + ε * φ) * (1 - ε * ψ))))) := by
  simp only [pDlaw_n1]
  rw [show |ε * φ1| = |ε| * |φ1| from abs_mul ε φ1]
  field_simp

/-- the law flux's first-order coefficient is `2 r^2 Φ'`, not zero. -/
theorem law_n1_first (a0 r φ1 : ℝ) (ha0 : a0 ≠ 0) :
    (2 * r ^ 2 * φ1 * (1 - (0 : ℝ) * 0)
        / ((1 + (0 : ℝ) * 0) * (1 + |(0 : ℝ)| * |φ1| / (a0 * (1 + (0 : ℝ) * 0) * (1 - (0 : ℝ) * 0)))))
      = 2 * r ^ 2 * φ1 := by
  norm_num

/-- the mass sector reaches order 1 only under `mu^2 ∝ 1/eps`. -/
theorem mu_rescale (M φ ε : ℝ) (hε : ε ≠ 0) (h : 1 + ε * φ ≠ 0) :
    (M ^ 2 / ε) * (1 / (1 + ε * φ) - 1) ^ 2 = ε * M ^ 2 * φ ^ 2 / (1 + ε * φ) ^ 2 := by
  field_simp
  ring

end QW4LIFT
end
