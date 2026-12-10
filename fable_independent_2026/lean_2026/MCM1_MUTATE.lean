import Mathlib

/-! MCM1 mutants: each claim below is false and its proof must fail (file exits 1, one error per mutant). -/

namespace MCM1_MUTATE

structure Cls where
  inputs : Nat
  fixedInWindow : Nat

/-- mutant 1: a planted lock (C3 with 0 inputs fixing kappa and L*) -/
def classes : List Cls := [⟨0, 0⟩, ⟨1, 0⟩, ⟨1, 0⟩, ⟨0, 2⟩, ⟨2, 0⟩]
def compresses (c : Cls) : Bool := decide (c.inputs < c.fixedInWindow)
theorem no_class_compresses : ∀ c ∈ classes, compresses c = false := by decide

/-- mutant 2: C3b (v = Lambda) inside the window -/
theorem c3b_inside : (21.8 : ℝ) ≤ (4.404e-5 / 3.0857e16 : ℝ) * 2 := by norm_num

/-- mutant 3: alpha = 1 gives kappa inside the window -/
theorem c4b_kappa_in : Real.sqrt (8 * Real.pi) ≤ (0.70 : ℝ) := by
  have hpi : Real.pi < 3.15 := Real.pi_lt_d2
  rw [Real.sqrt_le_left (by norm_num)]; nlinarith

/-- mutant 4: 5/7 inside the vev-grammar window -/
theorem five_sevenths_in : (0.7316 : ℝ) ≤ 5 / 7 := by norm_num

end MCM1_MUTATE
