import HIL1_SdS

/-! BHN2 Lean twin: the note's sentence on HIL1.varOKs_nontrivial with its hypothesis (the chart domain is not empty) dropped. It must FAIL: the cited theorem needs that hypothesis. The control (controls/BHN2_TWIN_nonempty.lean) is the same file with the mutation undone and
must compile. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open BHS1.A5 BHS1.A6 HIL1 HIL1.A7s

theorem bhn2_twin_nonempty {M Lam : ℝ} :
    ∃ (δ : BHS1.A7.Var) (Kc : Set X), VarOKs M Lam δ Kc ∧ (∀ a b x, δ.G a b x = δ.G b a x) ∧
      ∃ x, δ.G 0 0 x ≠ 0 :=
  varOKs_nontrivial hne
