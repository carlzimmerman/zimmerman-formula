import SQR1_Length

/-!
# SQR1, sabotage: altered targets, each proved FALSE

Nothing in this file is a target. Each theorem starts with "not": a target of this lane stops being true when one word or
power of it is changed. Information only; adopts nothing; moves no gate word.
-/

namespace SQR1.Altered

open SQR1

/-- the MOND radius itself obeys the three scalings -/
theorem rM_scales : Scales (fun G a M => Real.sqrt (G * M / a)) := by
  intro G a M l m t hG ha hM hl hm ht
  have h1 : l ^ 3 / m / t ^ 2 * G * (m * M) / (l / t ^ 2 * a) = l ^ 2 * (G * M / a) := by
    field_simp
  simp only
  rw [h1, Real.sqrt_mul (by positivity), Real.sqrt_sq hl.le]

/-- **T1 with the power G M / a in place of its root is false.** -/
theorem not_T1_wrong_power : ¬ ∀ f : ℝ → ℝ → ℝ → ℝ, Scales f → ∀ G a M : ℝ, 0 < G → 0 < a → 0 < M →
    f G a M = f 1 1 1 * (G * M / a) := fun h => by
  have := h _ rM_scales 4 1 1 (by norm_num) (by norm_num) (by norm_num)
  have h4 : Real.sqrt 4 = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  norm_num [h4] at this

/-- **T1 without the time scaling is false** (T2's statement, as a claim). -/
theorem not_T1_without_time : ¬ ∀ f : ℝ → ℝ → ℝ → ℝ, ScalesLM f → ∀ G a M : ℝ, 0 < G → 0 < a → 0 < M →
    f G a M = f 1 1 1 * Real.sqrt (G * M / a) := fun h => by
  obtain ⟨f, hf, hne⟩ := not_fixed_without_time
  exact hne (h f hf 2 1 1 (by norm_num) (by norm_num) (by norm_num))

/-- **T3 with v^2/a = G M / a is false.** -/
theorem not_T3_no_root : ¬ ∀ v G M a : ℝ, 0 < v → 0 < a → v ^ 4 = G * M * a → v ^ 2 / a = G * M / a := fun h => by
  have hs : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h4 : Real.sqrt 2 ^ 4 = 4 := by
    rw [show (4 : ℕ) = 2 * 2 by norm_num, pow_mul, hs]; norm_num
  have := h (Real.sqrt 2) 4 1 1 (Real.sqrt_pos.2 (by norm_num)) (by norm_num) (by rw [h4]; norm_num)
  rw [hs] at this
  norm_num at this

/-- **T4 with "at least 2" for every radius is false** (r = 1, R = 16: the ratio is 4/3). -/
theorem not_T4_two : ¬ ∀ r R : ℝ, 0 < r → 2 * r < R → 2 ≤ Real.log (R / r) / Real.log (R / (2 * r)) := fun h => by
  have := h 1 16 (by norm_num) (by norm_num)
  have e1 : Real.log (16 / 1) = 4 * Real.log 2 := by
    rw [show (16 : ℝ) / 1 = 2 ^ 4 by norm_num, Real.log_pow]; norm_num
  have e2 : Real.log (16 / (2 * 1)) = 3 * Real.log 2 := by
    rw [show (16 : ℝ) / (2 * 1) = 2 ^ 3 by norm_num, Real.log_pow]; norm_num
  have hl : 0 < Real.log 2 := Real.log_pos (by norm_num)
  rw [e1, e2, le_div_iff₀ (by positivity)] at this
  linarith

end SQR1.Altered

#print axioms SQR1.Altered.rM_scales
#print axioms SQR1.Altered.not_T1_wrong_power
#print axioms SQR1.Altered.not_T1_without_time
#print axioms SQR1.Altered.not_T3_no_root
#print axioms SQR1.Altered.not_T4_two
