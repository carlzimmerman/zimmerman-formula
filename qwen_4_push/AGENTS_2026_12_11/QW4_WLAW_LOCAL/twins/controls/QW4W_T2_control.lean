import QW4W_Local

/-!
# Control for twin T2 (must COMPILE): non-vacuity on the smooth class

Lane QW4W_WLAW_LOCAL (Claude B4). Information only; adopts nothing; changes no gate word.

The twin's mutation undone: the class the lane quantifies over is the SMOOTH class (`HIL1.A7s.VarOKs` /
`FEQ1.MVar`), and it contains a non-zero variation (`HIL1.varOKs_nontrivial`, instantiated at the hole chart by
`QW4W.witness_varOKs`). What holds only the zero variation is the ANALYTIC class `BHS1.A7.VarOK`, which no statement
of this lane uses.
-/

noncomputable section
namespace QW4W
open BHS1.A5 BHS1.A6

theorem control_T2_smooth_class_nonvacuous :
    ∃ (δ : BHS1.A7.Var) (Kc : Set X), HIL1.A7s.VarOKs 1 0 δ Kc ∧ ∃ x : X, δ.G 0 0 x ≠ 0 := by
  obtain ⟨δ, Kc, hok, -, hne⟩ := witness_varOKs
  exact ⟨δ, Kc, hok, hne⟩

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
