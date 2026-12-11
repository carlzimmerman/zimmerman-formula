import FEQ1_FRW
/-! FEQ1 control for twin T3 (must COMPILE): the twin's file with the mutation undone, so the twin's failure
is due to the mutation and not to the form of the file.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open FEQ1 BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff
theorem FEQ1_T3_control {I : Set ℝ} {a τ : ℝ → ℝ} (hD : FRWData I a τ) (Lam mu gam K : ℝ) (hK : K ≠ 0) {W F : ℝ → ℝ}
    {dF0 : ℝ} (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar (frwU I) δ Kc →
        HasDerivAt (dStot Lam mu gam K W F (frwG a) (frwTau τ) lam0 δ) 0 0) ↔
      ∀ t ∈ I, 3 * (deriv a t / a t) ^ 2 = Lam + mu ^ 2 * (deriv τ t ^ 2 - 1) ∧
        2 * a t * deriv (deriv a) t + deriv a t ^ 2 = Lam * a t ^ 2 - mu ^ 2 * a t ^ 2 * (deriv τ t - 1) ^ 2 ∧
        deriv (fun s => mu ^ 2 / K * a s ^ 3 * (deriv τ s - 1)) t = 0 :=
  frw_field_equations hD Lam mu gam K hK hWc hFc hW hW0 hF hF0
