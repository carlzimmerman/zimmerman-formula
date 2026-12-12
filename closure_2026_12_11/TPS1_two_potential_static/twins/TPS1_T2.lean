import TPS1_Equations

/-! # TPS1 twin T2: `two_to_one` with density slot rho - Lam/(2K) in place of rho - Lam/K; must FAIL to compile on the arithmetic.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace TPS1
open Set
open scoped ContDiff

variable {U : Set ℝ} {Φ Ψ : ℝ → ℝ}

theorem two_to_one_T2 {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (ρ : ℝ → ℝ) (hT : TData U Φ Ψ)
    (h1 : ∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0) (h2 : ∀ r ∈ U, EPsi K Lam Φ Ψ r = 0) :
    ∀ r ∈ U, FPC1A5.ELsph a0 K mu 0 Lam (fun t => ρ t - Lam / (2 * K)) Φ r = 0 := by
  intro r hr
  have hK0 : K ≠ 0 := ne_of_gt hK
  have dΦ := eq_dd hT.hU hT.Φ2 hr
  have dΨ := eq_dd hT.hU hT.Ψ2 hr
  have hA := (eq_A_diff dΦ dΨ).hasDerivAt
  have hB := (eq_B_diff ha dΦ).hasDerivAt
  have e2 := h2 r hr
  rw [eq_EPsi_val hA] at e2
  have k2 := eq_keyPsi hK0 Lam r (deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r)
  rw [e2, mul_zero] at k2
  have e1 := h1 r hr
  rw [eq_EPhi_val ha hA hB] at e1
  have k1 := eq_keyPhi hK0 mu Lam r (deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r)
    (deriv (fun t => t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t)) r) (Φ r) (ρ r)
  rw [e1, mul_zero] at k1
  rw [FPC1A5.ELsph_iff ha hK]
  have hKL : r ^ 2 * (K * (Lam / K)) = r ^ 2 * Lam := by rw [mul_div_cancel₀ _ hK0]
  linarith

end TPS1
end
