import FEQ1_Main
/-! FEQ1 twin T1 (must FAIL to compile): the total first variation with the sign of the clock term reversed
(- E_tau dtau in place of + E_tau dtau), claimed from the lane's theorem unchanged.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open FEQ1 BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff
theorem FEQ1_T1 {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}
    (Lam mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) :
    HasDerivAt (dStot Lam mu gam K W F Gf tau lam δ)
      (∫ x, ((∑ m, ∑ n, EG Lam mu gam K W F Gf tau lam m n x * δ.G m n x) - Etau mu K Gf tau x * δ.T x +
        ∑ c, EP gam dF0 Gf tau lam c x * δ.P c x)) 0 :=
  total_variation Lam mu gam K hWc hFc hW hW0 hF hF0 hbg hV
