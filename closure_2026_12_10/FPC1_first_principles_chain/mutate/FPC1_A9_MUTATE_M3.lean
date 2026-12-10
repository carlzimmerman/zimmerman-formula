import FPC1_A9
/-! FPC1 addendum A9 MUTATE twin (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. -/

/-! A9 E-M3: E2's derivatives (M' = 4 pi r^2 rho and phi' = g) claimed for a density with NO continuity hypothesis,
in general and at the step density rho = indicator [1, inf) at r = 1 (where M has left derivative 0 and right
derivative 4 pi). The proofs are E2's; the continuity they need is absent and must not be found. -/

open FPC1A9 FPC1A5 DRV1 Set

theorem A9_M3_no_continuity {ρ : ℝ → ℝ} (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (a0 K M0 : ℝ) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (Menc M0 ρ) (4 * Real.pi * r ^ 2 * ρ r) r ∧
      HasDerivAt (phiOf a0 K M0 ρ) (gof a0 K M0 ρ r) r := by
  have hc : Continuous ρ := by fun_prop
  exact ⟨Menc_hasDeriv hc M0 r, phiOf_hasDeriv hc a0 K M0 hr⟩

theorem A9_M3_step :
    HasDerivAt (Menc 0 (indicator (Ici 1) (fun _ => (1 : ℝ)))) (4 * Real.pi * 1 ^ 2 * 1) 1 := by
  have h := Menc_hasDeriv (ρ := indicator (Ici 1) (fun _ => (1 : ℝ))) (by fun_prop) 0 1
  simpa using h
