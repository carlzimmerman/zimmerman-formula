import SLP1_Main
/- Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/
/-! MUTATE T2: the radial variation removed: TPS1's two equations alone claimed to force c = 0 on TPS1's family
(twin must fail; the control keeps the radial equation at r = 1 as a hypothesis and must compile). -/
theorem SLP1_T2_claim : ∀ c : ℝ,
    (∀ r ∈ Set.Ioi (0 : ℝ), TPS1.EPhi 1 1 1 1 TPS1.rhow TPS1.Phiw (TPS1.Psiw c) r = 0 ∧
      TPS1.EPsi 1 1 TPS1.Phiw (TPS1.Psiw c) r = 0) → c = 0 := by
  intro c _
  exact (SLP1.witness_cfree.2.2 c).1 (by assumption)
