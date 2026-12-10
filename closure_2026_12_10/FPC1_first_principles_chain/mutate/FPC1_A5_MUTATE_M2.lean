import FPC1_A5
/-! FPC1 addendum A5 MUTATE twin (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. The reduction (A) -> L_static (QX17, JOINTS J3) is cited,
not formalised; the Lean starts at L_static. -/

/-! A5-M2: the law (AQUAL with muB) claimed from the action's EL with the cold term kept (mu_K > 0, Phi' > 0 so Phi
is not identically -C). The proof is `L5_aqual_iff_cold`'s backward step without ColdTermAbsent; it must not close
(and `FPC1A5.L5_P16_not_enough` exhibits a counter-instance). -/

open FPC1A5 DRV1

theorem A5_M2_law_with_cold_term (A : ActionStatic) (S : SphData A) (hμ : 0 < A.μK) :
    ∀ r, 0 < r → AQUALsph A.a0 A.K S.ρ S.φ r := by
  intro r hr
  have e := (ELsph_iff A.a0_pos A.K_pos A.μK A.C A.Λ S.ρ S.φ r).1 (S.EL_zero r hr)
  unfold AQUALsph
  linarith
