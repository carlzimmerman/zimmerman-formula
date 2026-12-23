import OPR2_Main
/-! Control: the same text unaltered; it must compile. Information only; adopts nothing; moves no gate word. -/
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
example (s M Lam mu gam K : ℝ) (hs : s ^ 2 = 1) (W F : ℝ → ℝ) (dF0 : ℝ) (h : WF W F dF0) :
    Stationary (Lam) mu gam K W F (cU M Lam) (cG s M Lam) Tc :=
  unit_clock_stationary h (cart_mbg s M Lam) (fun x _ => cart_norm x) fun x hx m n => cart_einstein hs hx m n
