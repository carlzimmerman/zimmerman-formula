import Mathlib
/-! STR1 (criteria frozen 530d953d21). kappa = 1/2 and 5.41 FITTED. Adopts nothing. -/
open Real

/-- no equal partition of the sky into N cells gives 1 sr per cell: 4 pi is not a natural number. -/
theorem str1_no_partition (N : ℕ) : 4 * π ≠ (N : ℝ) := by
  intro h
  have : π = ((N / 4 : ℚ) : ℝ) := by push_cast; linarith
  exact irrational_pi ⟨N / 4, this.symm⟩

/-- hemisphere cap: 2 pi (1 - cos (pi/2)) = 2 pi. -/
theorem str1_hemisphere : 2 * π * (1 - Real.cos (π / 2)) = 2 * π := by
  rw [Real.cos_pi_div_two]; ring

/-- full sky with f = 1/(2 pi): kappa^2 = 4 pi / (4 pi^2) = 1 / pi. -/
theorem str1_fullsky : (4 * π) / (4 * π ^ 2) = 1 / π := by
  field_simp [pi_pos.ne']; try ring
