import FPC1_BH
/-! FPC1 A8 (BH) MUTATE twin B-M2 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED.

B-M2: a falling clock (psi = 0 identically) carrying a NON-ZERO stiffness charge at mu_K != 0. The proof evaluates
the stiffness part at one point as `falling_cold_absent` does; it must not close (A8 `falling_branch`: the stiffness
part is 0 for every mu_K). -/

open FPC1BH FPC1A6

theorem BM2_falling_with_stiffness_charge {f : Fld} (hF : Falling f) (K μ : ℝ) (hK : K ≠ 0) (hμ : μ ≠ 0) :
    ∃ t x, stiffN K μ f t x ≠ 0 := by
  refine ⟨0, 0, ?_⟩
  simp only [stiffN, hF 0 0]
  intro h
  exact hμ (by nlinarith [h])
