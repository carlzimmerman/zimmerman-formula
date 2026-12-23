import OPR2_Main
/-! Altered twin: Lean must refuse this file. Information only; adopts nothing; moves no gate word. -/
open BHS1.A5 BHS1.A6 HIL1 FEQ1 OPR2
example (s M Lam : ℝ) (x : BHS1.A5.X) : ∑ a, ∑ b, cG s M Lam a b x * pd a (fun y : BHS1.A5.X => 2 * y 0) x *
    pd b (fun y : BHS1.A5.X => 2 * y 0) x = -1 := by
  have e : (fun y : BHS1.A5.X => (2 : ℝ) * y 0) = fun y => 2 * Tc y := rfl
  have h : ∀ a, pd a (fun y : BHS1.A5.X => (2 : ℝ) * y 0) x = 2 * (if a = 0 then 1 else 0) := fun a =>
    pd_of_hasDerivAt (by simpa using (coord_line x 0 a).const_mul (2 : ℝ) |>.congr_deriv (by simp [eq_comm]))
  simp only [h]
  simp [cG]
