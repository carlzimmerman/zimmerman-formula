import BHW1

/-! BHN2 Lean twin: the note's sentence on BHW1.wide_value_ne_zero with the hypothesis K != 0 dropped. It must FAIL: the cited theorem needs K != 0 (at K = 0 Lean's x/0 = 0 makes the case degenerate). The control (controls/BHN2_TWIN_Kzero.lean) is the same file with the mutation undone and
must compile. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open BHS1.A5 BHS1.A6 HIL1 FEQ1 BHW1

theorem bhn2_twin_Kzero (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hmu : mu ≠ 0)
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) :
    MBg (D6 (UW 1 0)) (giS 1 1 0) (fun x => 2 * x 0) lam0 ∧ ∃ (δ : BHS1.A7.Var) (Kc : Set X),
      MVar (D6 (UW 1 0)) δ Kc ∧ ∃ d : ℝ, d ≠ 0 ∧
        HasDerivAt (dStot 0 mu gam K W F (giS 1 1 0) (fun x => 2 * x 0) lam0 δ) d 0 :=
  wide_value_ne_zero mu gam K hmu hK hWc hFc hW hW0 hF hF0
