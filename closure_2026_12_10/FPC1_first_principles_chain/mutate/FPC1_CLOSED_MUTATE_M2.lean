import FPC1_CLOSED
/-! FPC1 A7 (CLOSED) MUTATE twin C-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

C-M2: the master with the vacuum postulate removed but kappa = 1/2 still concluded. `NoVac` is `ClosedPremises`
built on `Core` + `X_measured` without the field `vac`; the twin tries to rebuild the premises from it (the vacuum
postulate must then be proved) and conclude KappaHolds. -/

open Set FPC1 FPC1A5 FPC1Closed

structure NoVac extends Core where
  X_measured : X = 541 / 100
  E : EinsteinFRW G H0 X
  A : ActionStatic
  a0_tie : A.a0 = a0
  K_tie : A.K = 4 * Real.pi * G
  S : SphData A
  cold : ColdTermAbsent A S.φ (Ioi 0)
  M_pos : ∀ r, 0 < r → 0 < S.M r
  ρ_nonneg : ∀ r, 0 < r → 0 ≤ S.ρ r
  dΦ : ℝ → ℝ
  noSlip : P12NoSlip (deriv S.φ) dΦ
  m : ℝ
  m_pos : 0 < m
  m_lt_one : m < 1
  clock : FPC1A6.Fld
  clock_smooth : FPC1A6.SmF clock

theorem CM2_kappa_without_vacuum (P : NoVac) :
    P.a0 = 1 / 2 * P.c * Real.sqrt (P.G * rhoFoot P.G P.H0 P.ΩΛ P.footing) :=
  (closed_chain { P with vac := by first | assumption | (unfold VacuumSourced; simp) }).2.2.2.2.1.1
