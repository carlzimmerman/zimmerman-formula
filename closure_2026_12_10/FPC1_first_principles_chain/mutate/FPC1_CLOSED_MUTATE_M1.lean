import FPC1_CLOSED
/-! FPC1 A7 (CLOSED) MUTATE twin C-M1 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

C-M1: the master with `ColdTermAbsent` removed from the premises. `NoCold` is `ClosedPremises` without the field
`cold`; the twin tries to rebuild the premises from it (the cold term must then be proved) and conclude the master. -/

open Set FPC1 FPC1A5 FPC1Closed

structure NoCold extends FirstPrinciples where
  E : EinsteinFRW G H0 X
  A : ActionStatic
  a0_tie : A.a0 = a0
  K_tie : A.K = 4 * Real.pi * G
  S : SphData A
  M_pos : ∀ r, 0 < r → 0 < S.M r
  ρ_nonneg : ∀ r, 0 < r → 0 ≤ S.ρ r
  dΦ : ℝ → ℝ
  noSlip : P12NoSlip (deriv S.φ) dΦ
  m : ℝ
  m_pos : 0 < m
  m_lt_one : m < 1
  clock : FPC1A6.Fld
  clock_smooth : FPC1A6.SmF clock

theorem CM1_master_without_cold (P : NoCold) :
    ∃ Q : ClosedPremises, Q.A = P.A ∧
      (T8Holds Q ∧ ScreenHolds Q ∧ ActionLawHolds Q ∧ ClockHolds Q ∧ KappaHolds Q ∧ ScopeHolds) :=
  ⟨{ P with cold := fun r _ => by first | simp | positivity | nlinarith [P.A.μK_nonneg] }, rfl, closed_chain _⟩
