import BHW1
/-! BHW1 twin T1 (must FAIL to compile): the wide-chart stationarity claimed on the chart with the axis included (no condition on the polar angle), from the lane's theorem unchanged.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open BHW1 FEQ1 BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff
theorem BHW1_T1 {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X} (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ}
    {dF0 : ℝ} (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hV : MVar ({y : X | y 1 ∈ UW M Lam}) δ Kc) :
    HasDerivAt (dStot Lam mu gam K W F (giS s M Lam) (Tc) lam0 δ) 0 0 :=
  wide_total_stationary hs mu gam K hWc hFc hW hW0 hF hF0 hV
