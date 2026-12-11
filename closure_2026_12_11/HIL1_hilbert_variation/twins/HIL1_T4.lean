import HIL1_Witness
/-! HIL1 twin T4 (must FAIL to compile): the non-zero admissible variation of H3 claimed at the analytic level (the
bare top of the smoothness scale), from the lane's witness unchanged. An analytic field with compact support inside a
proper open set is zero, so no proof of this form can exist; here the lane's own witness is shown not to give it.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. -/
open HIL1 BHS1.A5 BHS1.A6
theorem HIL1_T4 {U : Set X} (hU : IsOpen U) {x0 : X} (hx0 : x0 ∈ U) :
    ∃ dG Kc, (∀ a b, ContDiff ℝ (⊤ : WithTop ℕ∞) (dG a b)) ∧ Variation U dG Kc ∧ dG 0 0 x0 ≠ 0 := by
  obtain ⟨dG, Kc, h, h0⟩ := variation_nontrivial hU hx0
  exact ⟨dG, Kc, fun a b => h.smooth a b, h, h0⟩
