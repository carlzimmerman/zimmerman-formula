import QW4LIFT_Order

/-! Twin T4 (must FAIL). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

MUTATION: the law sector's flux `dD/dn1` is claimed to be order 2 (zero first-order coefficient), i.e. the law
sector is claimed to sit at the same order in the N slot as in the A and R slots. This must fail on content:
`law_n1_first` gives the coefficient `2 r^2 Phi'`.
-/

noncomputable section
namespace QW4LIFT

theorem twin_law_flux_zero {r φ1 : ℝ} (hr : r ≠ 0) (hφ1 : φ1 ≠ 0) :
    2 * r ^ 2 * φ1 = 0 := by
  have h1 : 0 < r ^ 2 := by positivity
  have h3 : 0 < r ^ 2 * φ1 ^ 2 := by
    have : 0 < φ1 ^ 2 := by positivity
    positivity
  -- MUTATION: the flux's first-order coefficient is claimed zero
  nlinarith [h3]

end QW4LIFT
