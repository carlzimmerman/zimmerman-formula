import BHS1.Variations

/-! CONTROL C2 (must COMPILE): T2's statement with the mutation undone — the genuine ordering lemma at
the arguments the record supplies (r1 <= r2, R2 < R1). -/

set_option linter.unusedVariables false

namespace QW4A1

theorem no_monotone_key_control (r1 r2 R1 R2 : ℝ) (h12 : r1 ≤ r2) (hR : R2 < R1) :
    ¬ ∃ f : ℝ → ℝ, Monotone f ∧ f r1 = R1 ∧ f r2 = R2 := by
  rintro ⟨f, hf, h1, h2⟩
  have h := hf h12
  linarith

end QW4A1
