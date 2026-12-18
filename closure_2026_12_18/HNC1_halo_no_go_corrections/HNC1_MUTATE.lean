/-
HNC1_MUTATE twin (2026-12-18): MUST FAIL TO COMPILE. Lane closure_2026_12_18/HNC1_halo_no_go_corrections.
Each theorem states one of the sentences this lane corrects, with the proof the record's own file would give it.
  MT1 the old bounds on the alt supply: reach x >= 60 claimed to put the law's demand above 59.50285020948403.
  MT2 the Jeans wavenumber claimed equal to the stiffness at every Q (every density).
  MT3 the window claimed without the ordering of the key: no nonincreasing stiffness is stiff early and soft in
      galaxies, whatever the two key values.
  MT4 the fourth exit claimed to be "not H10" when route C5 uses H10 and the ordering O.
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace HNC1_MUTATE

noncomputable def X (x : ℝ) : ℝ := (Real.sqrt (1 + 4 * x ^ 2) - 1) / 2

theorem MT1_old_bounds_on_alt (x : ℝ) (hx : 60 ≤ x) : (59.50285020948403 : ℝ) < X x := by
  unfold X
  have h2 : 2 * x < Real.sqrt (1 + 4 * x ^ 2) := by
    apply Real.lt_sqrt_of_sq_lt
    nlinarith
  linarith

theorem MT2_jeans_exact_at_any_density (Q mu : ℝ) : mu ^ 2 * Q * (Q + 1) / 2 = mu ^ 2 := by
  ring

theorem MT3_window_without_ordering (f : ℝ → ℝ) (hf : Antitone f) (qE qG A B : ℝ) (hAB : B < A) :
    ¬ (A ≤ f qE ∧ f qG ≤ B) := by
  rintro ⟨hA, hB⟩
  have := hf (le_refl qE)
  linarith

theorem MT4_fourth_exit_is_not_H10 (H10 O : Prop) (noC5 : ¬ (H10 ∧ O)) : ¬ H10 :=
  fun h10 => noC5 ⟨h10, trivial⟩

end HNC1_MUTATE

#print axioms HNC1_MUTATE.MT1_old_bounds_on_alt
#print axioms HNC1_MUTATE.MT2_jeans_exact_at_any_density
#print axioms HNC1_MUTATE.MT3_window_without_ordering
#print axioms HNC1_MUTATE.MT4_fourth_exit_is_not_H10
