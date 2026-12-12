import SLP1_Main
/- Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/
/-! Control of MUTATE T2: the radial equation at r = 1 kept as a hypothesis. -/
theorem SLP1_T2_claim : ∀ c : ℝ,
    (∀ r ∈ Set.Ioi (0 : ℝ), TPS1.EPhi 1 1 1 1 TPS1.rhow TPS1.Phiw (TPS1.Psiw c) r = 0 ∧
      TPS1.EPsi 1 1 TPS1.Phiw (TPS1.Psiw c) r = 0) →
    SLP1.E1 1 1 (deriv TPS1.Phiw 1) (deriv (TPS1.Psiw c) 1) = 0 → c = 0 := by
  intro c _ _
  exact (SLP1.witness_cfree.2.2 c).1 (by assumption)
