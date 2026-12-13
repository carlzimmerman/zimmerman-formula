import QW4LIFT_Lift

/-! Twin T2 (must FAIL). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

MUTATION: the time cutoff's non-vanishing (`∫ chi ≠ 0`) is DROPPED: the factorisation `(∫ chi) * X = 0` is
read as `X = 0`. This must fail on content: with `∫ chi = 0` the product vanishes for every `X`.
-/

noncomputable section
namespace QW4LIFT

theorem twin_time_factor_dropped (A X : ℝ) (h : A * X = 0) : X = 0 := by
  rcases mul_eq_zero.mp h with h1 | h1
  · -- MUTATION: `A = 0` is claimed impossible although the time cutoff may have zero total integral
    linarith
  · exact h1

end QW4LIFT
