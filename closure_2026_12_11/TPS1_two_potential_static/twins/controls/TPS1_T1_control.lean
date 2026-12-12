import TPS1_Equations

/-! # TPS1 twin T1: `slip_first_integral` with Lam * r ^ 3 / 3 in place of Lam * r ^ 3 / 2; CONTROL (mutation undone); must compile.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace TPS1
open Set
open scoped ContDiff

variable {U : Set ℝ} {Φ Ψ : ℝ → ℝ}

theorem slip_first_integral_T1 {K : ℝ} (hK : 0 < K) (Lam : ℝ) (hT : TData U Φ Ψ) (hc : IsPreconnected U) :
    (∀ r ∈ U, EPsi K Lam Φ Ψ r = 0) ↔
      ∃ c : ℝ, ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c := by
  have hK0 : K ≠ 0 := ne_of_gt hK
  constructor
  · intro h
    have hAd : ∀ r ∈ U, DifferentiableAt ℝ (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r := fun r hr =>
      eq_A_diff (eq_dd hT.hU hT.Φ2 hr) (eq_dd hT.hU hT.Ψ2 hr)
    have hg : ∀ r ∈ U, HasDerivAt (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t) - (Lam * t ^ 3 / 2 + 0))
        (deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r - 3 * Lam * r ^ 2 / 2) r := fun r hr =>
      (hAd r hr).hasDerivAt.sub (eq_poly Lam 0 r)
    obtain ⟨a, ha⟩ := hT.hU.exists_is_const_of_deriv_eq_zero hc
      (fun r hr => (hg r hr).differentiableAt.differentiableWithinAt)
      (by
        intro r hr
        rw [(hg r hr).deriv]
        have e := h r hr
        rw [eq_EPsi_val (hAd r hr).hasDerivAt] at e
        have e2 := eq_keyPsi hK0 Lam r (deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r)
        rw [e, mul_zero] at e2
        simp only [Pi.zero_apply]; linarith)
    refine ⟨a, fun r hr => ?_⟩
    have := ha r hr
    linarith
  · rintro ⟨c, hs⟩ r hr
    have hA : HasDerivAt (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) (3 * Lam * r ^ 2 / 2) r := by
      refine (eq_poly Lam c r).congr_of_eventuallyEq ?_
      filter_upwards [hT.hU.mem_nhds hr] with t ht
      show t ^ 2 * (deriv Ψ t - deriv Φ t) = Lam * t ^ 3 / 2 + c
      rw [hs t ht]
    rw [eq_EPsi_val hA]
    field_simp; ring

end TPS1
end
