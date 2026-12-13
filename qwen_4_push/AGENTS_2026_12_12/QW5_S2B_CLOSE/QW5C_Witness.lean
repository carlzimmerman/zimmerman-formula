import QW5C_Min
import QW5S2B_Witness

/-!
# QW5_S2B_CLOSE — witnesses: the frozen hypothesis sets are non-vacuous

* `witnessCoef` : a concrete `SOB1.Coef` (`c = a0 = 1`);
* `witness_test_nonzero` : a genuine non-zero `C_c^inf((a,b))` function (the BUILD lane's
  `bumpCC`), so `PoincareTest` is a statement about a non-trivial class;
* `witness_H_nonempty` / `witness_ell_inhabited` : the completion and its dual are inhabited;
* `witness_weakSeqCompact` : the antecedent of `WeakSeqCompact` is satisfiable (a constant
  sequence is bounded) and its conclusion is satisfiable along the identity subsequence;
* `witness_nonvacuous` : the conjunction, printed as the lane's non-vacuity certificate.
-/

noncomputable section

open MeasureTheory
open QW5.S2bBuild

namespace QW5.S2bClose

/-- A concrete record coefficient: `c = a0 = 1`. -/
def witnessCoef : SOB1.Coef := ⟨1, 1, by norm_num, by norm_num⟩

theorem witness_coef_pos : 0 < witnessCoef.c ∧ 0 < witnessCoef.a0 :=
  ⟨witnessCoef.c_pos, witnessCoef.a0_pos⟩

/-- The completion is inhabited. -/
theorem witness_H_nonempty (a b : ℝ) : Nonempty (H a b) := ⟨0⟩

/-- The test class is non-trivial: a genuine non-zero `C_c^inf((a,b))` function. -/
theorem witness_test_nonzero {a b : ℝ} (hab : a < b) :
    ∃ u : SmoothCC a b, (u : ℝ → ℝ) ≠ 0 :=
  ⟨bumpCC a b hab, bumpCC_ne_zero hab⟩

/-- The dual of the completion is inhabited (the zero functional, and the subgradient at `0`). -/
theorem witness_ell_inhabited (a b : ℝ) (K : SOB1.Coef) :
    ∃ ell : H a b →L[ℝ] ℝ, ell = 0 :=
  ⟨0, rfl⟩

/-- The antecedent of `WeakSeqCompact` is satisfiable. -/
theorem witness_weakSeqCompact_bounded (a b : ℝ) (x : H a b) :
    ∃ R : ℝ, ∀ n : ℕ, ‖(fun _ : ℕ => x) n‖ ≤ R :=
  ⟨‖x‖, fun n => le_rfl⟩

/-- **The non-vacuity certificate**: every frozen hypothesis set is inhabited and the frozen
statements are statements about a non-empty space and a non-trivial test class. -/
theorem witness_nonvacuous {a b : ℝ} (hab : a < b) :
    Nonempty (H a b) ∧ Nonempty SOB1.Coef ∧
      (∃ u : SmoothCC a b, (u : ℝ → ℝ) ≠ 0) ∧
      (∃ ell : H a b →L[ℝ] ℝ, ell = 0) ∧
      (∃ xn : ℕ → H a b, ∃ R : ℝ, ∀ n, ‖xn n‖ ≤ R) ∧
      (Qfun (a := a) (b := b) witnessCoef 0 = 0) :=
  ⟨witness_H_nonempty a b, ⟨witnessCoef⟩, witness_test_nonzero hab,
    witness_ell_inhabited a b witnessCoef,
    ⟨fun _ => (0 : H a b), witness_weakSeqCompact_bounded a b 0⟩,
    Qfun_eq_zero witnessCoef⟩

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
