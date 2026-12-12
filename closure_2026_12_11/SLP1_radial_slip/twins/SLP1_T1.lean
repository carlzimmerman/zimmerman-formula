import SLP1_Main
/- Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/
/-! MUTATE T1: the sign of Lam in the first-order radial residual flipped (twin must fail; control has the
original sign and must compile). -/
theorem SLP1_T1_claim {a0 : ℝ} (ha0 : 0 < a0) (Lam mu r φ ψ φ1 ψ1 : ℝ) :
    HasDerivAt (SLP1.weak a0 Lam mu r φ ψ φ1 ψ1) (2 * r * (ψ1 - φ1) + Lam * r ^ 2) 0 := by
  convert SLP1.weak_first_order ha0 Lam mu r φ ψ φ1 ψ1 using 1
  unfold SLP1.E1
  ring
