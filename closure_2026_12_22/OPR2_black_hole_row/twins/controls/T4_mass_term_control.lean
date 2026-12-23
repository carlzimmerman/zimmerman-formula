import OPR2_Main
/-! Control: the same text unaltered; it must compile. Information only; adopts nothing; moves no gate word. -/
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
example (s M Lam r : ℝ) (hs : s ^ 2 = 1) (hr : r ∈ BHW1.UW M Lam) :
    3 * aR s M Lam r ^ 2 + 4 * aR s M Lam r * a1R s M Lam r * r ^ 2 = Lam := by
  have h := H1R hs hr
  linarith
