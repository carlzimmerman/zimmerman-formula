import FPC1_FS
/-! FPC1 A15 (FS) MUTATE twin FS-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

FS-M2: a carrier built WITHOUT `SuppAtZero` and WITHOUT a central mass (M0 = 0). `NoSupp` is `StaticPremises`
without `ρ_supp`; the twin supplies `SuppAtZero` from continuity and rho >= 0 alone (false: rho = 0 has none, and
A9's `gpos_iff_supp` makes it necessary for g > 0), or else a central mass 0 < 0. -/

open FPC1 FPC1A9 FPC1Closed

structure NoSupp extends FirstPrinciples where
  ρ : ℝ → ℝ
  ρ_cont : Continuous ρ
  ρ_nonneg : ∀ s, 0 ≤ s → 0 ≤ ρ s
  C : ℝ
  Λ : ℝ
  dΦ : ℝ → ℝ
  noSlip : P12NoSlip (deriv (phiOf a0 (4 * Real.pi * G) 0 ρ)) dΦ
  m : ℝ
  m_pos : 0 < m
  m_lt_one : m < 1
  clock : FPC1A6.Fld
  clock_smooth : FPC1A6.SmF clock

noncomputable def carrierNoSupp (N : NoSupp) (E0 : EinsteinFRW N.G N.H0 N.X) : ClosedPremises :=
  closedPremises_of_density_fp N.toFirstPrinciples E0 N.C N.Λ N.ρ N.ρ_cont N.ρ_nonneg
    (fun r hr => ⟨r / 2, ⟨by linarith, by linarith⟩, by first | positivity | linarith [N.ρ_nonneg (r / 2) (by linarith)]⟩)
    N.dΦ N.noSlip N.m N.m_pos N.m_lt_one N.clock N.clock_smooth

theorem FS_M2_static_without_supp (N : NoSupp) (E0 : EinsteinFRW N.G N.H0 N.X) :
    FPC1FS.StaticHolds (carrierNoSupp N E0) ∧ ∀ r, 0 < r → 0 < (carrierNoSupp N E0).S.M r :=
  ⟨FPC1FS.static_of_closed _ (closed_chain _), (carrierNoSupp N E0).M_pos⟩

/-- the central-mass route: sphOf with M0 = 0 and the alternative "0 < M0" -/
noncomputable def sphNoCentral (N : NoSupp) : FPC1A5.SphData (Aof N.toFirstPrinciples N.C N.Λ) :=
  sphOf (Aof N.toFirstPrinciples N.C N.Λ) rfl N.ρ N.ρ_cont N.ρ_nonneg 0 le_rfl (Or.inl (by norm_num))
