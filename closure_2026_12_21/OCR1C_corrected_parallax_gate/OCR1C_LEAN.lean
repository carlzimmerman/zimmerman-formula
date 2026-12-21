import Mathlib
/-! OCR1C: the gate rule on the read medians, and why the metallicity step fails for distant stars. No axiom is declared. -/
namespace OCR1C
def Gate (m : ℝ) : Prop := 0.93 ≤ m ∧ m ≤ 1.07
theorem raw_fails {m : ℝ} (h : m = 0.7845) : ¬ Gate m := by rintro ⟨h1, _⟩; subst h; norm_num at h1
theorem corrected_passes {m : ℝ} (h : m = 1.0338) : Gate m := by subst h; constructor <;> norm_num
theorem wrong_sign_fails {m : ℝ} (h : m = 0.6181) : ¬ Gate m := by rintro ⟨h1, _⟩; subst h; norm_num at h1
theorem stretched_fails {m : ℝ} (h : m = 1.1889) : ¬ Gate m := by rintro ⟨_, h2⟩; subst h; norm_num at h2
/-- OCR1's step sets [Fe/H] = 0.57 - 0.060 R and adds -0.520 [Fe/H] to the absolute magnitude: beyond 700 kpc that makes the star over 21 mag too faint
in absolute terms, i.e. more than a factor 10^4 too close (5 log10 of the distance ratio is the magnitude error). -/
theorem step_runs_away {R : ℝ} (h : 700 ≤ R) : 21 < -0.520 * (0.57 - 0.060 * R) := by norm_num; linarith
theorem step_small_in_disc {R : ℝ} (h0 : 4 ≤ R) (h1 : R ≤ 20) : |(-0.520) * (0.57 - 0.060 * R)| < 0.33 := by
  rw [abs_lt]; constructor <;> norm_num <;> linarith
end OCR1C
#print axioms OCR1C.corrected_passes
#print axioms OCR1C.step_runs_away
