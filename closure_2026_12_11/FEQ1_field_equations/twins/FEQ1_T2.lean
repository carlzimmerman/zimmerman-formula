import FEQ1_Main
/-! FEQ1 twin T2 (must FAIL to compile): the matter first variation with the P density stripped of its factor
(1 + gam F'(0)), claimed from the lane's theorem unchanged.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open FEQ1 BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff
theorem FEQ1_T2 {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}
    (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) :
    HasDerivAt (dSm mu gam K W F Gf tau lam δ)
      (∫ x, ((∑ m, ∑ n, sq Gf x * TmF mu gam K W F Gf tau lam m n x * δ.G m n x) + Etau mu K Gf tau x * δ.T x +
        ∑ c, sq Gf x * (∑ b, Gf c b x * (bj Gf tau lam x).A b + lam x * (bj Gf tau lam x).nu c) * δ.P c x)) 0 :=
  matter_variation mu gam K hWc hFc hW hW0 hF hF0 hbg hV
