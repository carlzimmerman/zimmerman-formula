import HIL1_SdS

/-! BHN2 Lean twin control: the statement as the note states it (the twin BHN2_TWIN_nonempty.lean with its mutation undone).
It must compile. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED. -/

open BHS1.A5 BHS1.A6 HIL1 HIL1.A7s

theorem bhn2_twin_nonempty {M Lam : ℝ} (hne : (D6 (US M Lam)).Nonempty) :
    ∃ (δ : BHS1.A7.Var) (Kc : Set X), VarOKs M Lam δ Kc ∧ (∀ a b x, δ.G a b x = δ.G b a x) ∧
      ∃ x, δ.G 0 0 x ≠ 0 :=
  varOKs_nontrivial hne
