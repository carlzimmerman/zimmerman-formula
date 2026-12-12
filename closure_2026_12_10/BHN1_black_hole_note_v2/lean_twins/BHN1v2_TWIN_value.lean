import HIL1_SdS

/-! BHN1 version 2, Lean twin: the note's main sentence with the derivative 1 in place of 0. It must FAIL to
compile: the cited theorem gives the value 0, so this proof term does not have the twin's type. The control
(controls/BHN1v2_TWIN_value.lean) is the same file with 0 and must compile. Carl's decision (2026-12-11). -/

open BHS1.A5 HIL1 HIL1.A7s

theorem bhn1v2_twin {s M Lam : ℝ} (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ}
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) {δ : BHS1.A7.Var} {Kc : Set X} (hok : VarOKs M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε + ∫ x, BHS1.A7.Phi mu gam K W F (vS s M Lam) δ (ε, x)) 1 0 :=
  total_action_stationary hs mu gam K hWc hFc hW hW0 hF hF0 hok hsym
