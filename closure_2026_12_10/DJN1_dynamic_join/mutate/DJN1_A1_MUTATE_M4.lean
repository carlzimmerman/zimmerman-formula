import DJN1_A1

/-! DJN1 A1 MUTATE twin. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. This file must FAIL to compile, on the planted claim (the import succeeds). -/

open DJN1A1

/-- A1-M4 (planted): the supply bound with the inequality reversed -/
theorem A1M4_reversed (a b : ℝ) (hab : a ≤ b) (g F F' : ℝ → ℝ) (hg : ContinuousOn g (Set.Icc a b))
    (hF : ∀ y ∈ Set.Icc a b, HasDerivAt F (F' y) y) (hF' : ContinuousOn F' (Set.Icc a b))
    (hpos : ∀ y ∈ Set.Icc a b, 0 ≤ g y + F' y) :
    ∫ y in a..b, g y ≤ F a - F b := by
  exact supply_lemma a b hab g F F' hg hF hF' hpos
