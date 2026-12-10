import FPC1_FS
/-! FPC1 A15 (FS) MUTATE twin FS-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

FS-M3: `static_chain` claimed for a carrier whose action has stiffness mu_K = 1. The carrier is A9's
`closedPremises_of_density` with the action `Aof` raised to mu_K = 1; A9 needs mu_K = 0 (A5 `L5_cold_iff_muK_zero`:
the cold term is absent on r > 0 iff mu_K = 0), so the stiffness hypothesis must not close. -/

open FPC1 FPC1A9 FPC1Closed FPC1FS

/-- A9's action at the principles' a0 and K = 4 pi G, with stiffness 1 -/
noncomputable def Astiff (SP : StaticPremises) : FPC1A5.ActionStatic :=
  { Aof SP.toFirstPrinciples SP.C SP.Λ with μK := 1, μK_nonneg := zero_le_one }

noncomputable def carrierStiff (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) : ClosedPremises :=
  closedPremises_of_density SP.toFirstPrinciples E0 (Astiff SP) rfl rfl (by simp [Astiff]) SP.ρ SP.ρ_cont
    SP.ρ_nonneg SP.ρ_supp SP.dΦ SP.noSlip SP.m SP.m_pos SP.m_lt_one SP.clock SP.clock_smooth

theorem FS_M3_static_chain_stiff (SP : StaticPremises) (E0 : EinsteinFRW SP.G SP.H0 SP.X) :
    (carrierStiff SP E0).A.μK = 1 ∧ StaticHolds (carrierStiff SP E0) :=
  ⟨rfl, static_of_closed _ (closed_chain _)⟩
