import Mathlib

/-!
# CNG2 addendum A1 false twin — must FAIL to build (3 errors expected)

1. `mut_equal_speeds`: A = B (every speed² = 1) claimed to have a superluminal mode.
2. `mut_newtonian`: the Newtonian a = y claimed to satisfy a > y a' (ν never decreases).
3. `mut_no_premise`: the no-go with P-AADNR removed.
-/

namespace DriftNoGoMutate

open Matrix

def qf {n : ℕ} (A : Matrix (Fin n) (Fin n) ℝ) (v : Fin n → ℝ) : ℝ := v ⬝ᵥ (A *ᵥ v)
def AllSubluminal {n : ℕ} (A B : Matrix (Fin n) (Fin n) ℝ) : Prop := ∀ w, qf B w ≤ qf A w

theorem mut_equal_speeds : ¬ AllSubluminal (1 : Matrix (Fin 1) (Fin 1) ℝ) 1 := by
  intro h
  exact h

theorem mut_newtonian {y : ℝ} (hy : 0 < y) : y * deriv (fun x : ℝ => x) y < y := by
  simp
  linarith

theorem mut_no_premise {Theory : Type} (UVAnalytic : Theory → Prop)
    (Superluminal : Theory → Prop) (hS : ∀ T, Superluminal T) :
    ∀ T, ¬ UVAnalytic T := by
  intro T hU
  exact hS T

end DriftNoGoMutate
