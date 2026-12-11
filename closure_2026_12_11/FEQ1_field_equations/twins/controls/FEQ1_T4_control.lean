import FEQ1_Main
/-! FEQ1 control for twin T4 (must COMPILE): the twin's file with the mutation undone, so the twin's failure
is due to the mutation and not to the form of the file.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open FEQ1 BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff
theorem FEQ1_T4_control {U : Set X} (hU : IsOpen U) {x0 : X} (hx0 : x0 ∈ U) :
    ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc ∧ ContDiff ℝ ∞ δ.T ∧ δ.T x0 ≠ 0 := by
  obtain ⟨δ, Kc, h, -, hT, -, -⟩ := mvar_nontrivial hU hx0
  exact ⟨δ, Kc, h, h.cT, hT⟩
