import FEQ1_Main
/-! FEQ1 twin T4 (must FAIL to compile): the non-zero admissible variation of N1 claimed at the analytic level (the
bare top of the smoothness scale), from the lane's witness unchanged. An analytic field with compact support inside
a proper open set is zero, so no proof of this form can exist; here the lane's own witness is shown not to give it.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open FEQ1 BHS1.A5 BHS1.A6 HIL1
theorem FEQ1_T4 {U : Set X} (hU : IsOpen U) {x0 : X} (hx0 : x0 ∈ U) :
    ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc ∧ ContDiff ℝ (⊤ : WithTop ℕ∞) δ.T ∧ δ.T x0 ≠ 0 := by
  obtain ⟨δ, Kc, h, -, hT, -, -⟩ := mvar_nontrivial hU hx0
  exact ⟨δ, Kc, h, h.cT, hT⟩
