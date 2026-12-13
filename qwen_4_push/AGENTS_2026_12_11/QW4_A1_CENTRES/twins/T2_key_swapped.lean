import BHS1.Variations

/-! TWIN T2 (must FAIL to compile): the no-key theorem with the arguments swapped, so that the
object it denies is in fact consistent (f = fun r => r + 1 is monotone with f 1 = 2 and f 0 = 1).
A twin that compiles would mean the ordering lemma was mis-stated. -/

set_option linter.unusedVariables false

namespace QW4A1

theorem no_monotone_key_swapped (R1 R2 : ℝ) (hR : R2 < R1) :
    ¬ ∃ f : ℝ → ℝ, Monotone f ∧ f 1 = R1 ∧ f 0 = R2 := by
  rintro ⟨f, hf, h1, h2⟩
  have h := hf (show (0:ℝ) ≤ 1 by norm_num)
  linarith

end QW4A1
