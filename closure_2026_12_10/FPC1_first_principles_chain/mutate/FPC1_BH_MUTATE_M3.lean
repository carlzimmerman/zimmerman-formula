import FPC1_BH
/-! FPC1 A8 (BH) MUTATE twin B-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

B-M3: the master without the CITED STEP `fe` (the reduced field equations of action (A) on the falling clock) but
with the horizon conclusions that depend on it. `NoFE` is `BHPremises` without `fe`; the twin tries to rebuild the
premises from it (the field equations must then be proved for arbitrary metric functions) and conclude the Killing
horizon and the master. -/

open FPC1BH FPC1Closed

structure NoFE (P : ClosedPremises) where
  Mbh : ℝ
  Mbh_pos : 0 < Mbh
  G : ℝ
  G_tie : G = P.G
  a0 : ℝ
  a0_tie : a0 = P.a0
  Λ : ℝ
  Λ_nonneg : 0 ≤ Λ
  Frad : ℝ → ℝ
  Nlap : ℝ → ℝ
  q : ℝ
  hp : ℝ → ℝ
  j1 : ℝ
  j1_law : j1 = a0 / P.A.K * deriv (fun x : ℝ => x - Real.log (1 + x)) 0
  mass_at : ∃ r0, 0 < r0 ∧ r0 * (1 - Frad r0) - Λ * r0 ^ 3 / 3 = 2 * mGeo G Mbh P.c
  q_one : q = 1
  falling : ∀ r, Ext (mGeo G Mbh P.c) Λ r → q ^ 2 / Nlap r - Frad r * hp r ^ 2 = 1

theorem BM3_horizon_without_fe (P : ClosedPremises) (N : NoFE P) :
    ∃ B : BHPremises P, B.Nlap = N.Nlap ∧
      (N.Λ = 0 → ∀ r, 0 < r → (N.Nlap r = 0 ↔ r = 2 * mGeo N.G N.Mbh P.c)) ∧
      ((T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) ∧ BHHolds P B) := by
  let B : BHPremises P :=
    { N with
      fe := { hamiltonian := fun _ r _ => ⟨by first | fun_prop | simp, by first | simp | ring_nf | linarith⟩
              lapse := fun _ r _ => by first | rfl | simp } }
  exact ⟨B, rfl, fun hΛ r hr => (B.horizon_holds).2.1 hΛ |>.2 r hr, closed_chain_bh P B⟩
