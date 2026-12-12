import TPS1_Var

/-! # TPS1 twin T4

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

tvar_equations with the Psi equation dropped from the right side (false: at a0 = K = mu = Lam = 1,
Phi = Psi = 0, rho = -1/2 on r > 0, EPhi = 0 but EPsi = -3 r^2/2). Must fail on the content.
-/

noncomputable section
namespace TPS1
open Set MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {Φ Ψ ρ : ℝ → ℝ}

/-- V3 (main of block 4): stationary under every admissible variation iff both equations hold on U. -/
theorem tvar_equations_T4 {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (hT : TData U Φ Ψ)
    (hρ : ContinuousOn ρ U) :
    (∀ (δΦ δΨ : ℝ → ℝ) (Kc : Set ℝ), TVar U δΦ δΨ Kc → HasDerivAt (dS a0 K mu Lam ρ Φ Ψ δΦ δΨ) 0 0) ↔
      ∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0 := by
  obtain ⟨cE1, cE2⟩ := tv_E_cont (K := K) ha mu Lam hT hρ
  constructor
  · intro hall
    have h1 : ∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0 := tv_fund hT.hU cE1 fun φ hφ hcs hsU => by
      have hv : TVar U φ (fun _ => 0) (tsupport φ) := ⟨hφ, contDiff_const, hcs, hsU, subset_rfl, by simp⟩
      have h := (tvar_value ha hK mu Lam hT hρ hv).unique (hall _ _ _ hv)
      simp only [mul_zero, add_zero, neg_eq_zero] at h
      rw [← h]; congr 1; funext x; ring
    have h2 : ∀ r ∈ U, EPsi K Lam Φ Ψ r = 0 := tv_fund hT.hU cE2 fun φ hφ hcs hsU => by
      have hv : TVar U (fun _ => 0) φ (tsupport φ) := ⟨contDiff_const, hφ, hcs, hsU, by simp, subset_rfl⟩
      have h := (tvar_value ha hK mu Lam hT hρ hv).unique (hall _ _ _ hv)
      simp only [mul_zero, zero_add, neg_eq_zero] at h
      rw [← h]; congr 1; funext x; ring
    intro r hr
    simp [h1 r hr, h2 r hr]
  · intro hE δΦ δΨ Kc hv
    have h := tvar_value ha hK mu Lam hT hρ hv
    have hz : ∀ r, EPhi a0 K mu Lam ρ Φ Ψ r * δΦ r + EPsi K Lam Φ Ψ r * δΨ r = 0 := by
      intro r
      by_cases hr : r ∈ U
      · have hEr := hE r hr
        simp [hEr]
      · have hrK : r ∉ Kc := fun h' => hr (hv.hKU h')
        simp [(tv_off hv.sΦ hrK).1, (tv_off hv.sΨ hrK).1]
    simp only [hz, integral_zero, neg_zero] at h
    exact h

end TPS1
end
