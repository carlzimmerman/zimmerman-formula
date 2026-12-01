import Mathlib
/-! PEV1 (criteria frozen ce81166451). kappa = 1/2 and 5.41 FITTED. Adopts nothing. -/
open Real

/-- hemi-3-sphere under V5: sqrt(pi^2)/(2 pi) = 1/2 (pi-free value from a pi-even measure; excluded by T2). -/
theorem pev1_hemi_half : Real.sqrt (π ^ 2) / (2 * π) = 1 / 2 := by
  rw [Real.sqrt_sq pi_pos.le]; field_simp

/-- isotropic ball rows: kappa^2 = q * pi with q rational is never 1/4. -/
theorem pev1_ball_not_half (q : ℚ) : (q : ℝ) * π ≠ 1 / 4 := by
  intro h
  have hq : (q : ℝ) ≠ 0 := by rintro h0; rw [h0] at h; norm_num at h
  have : π = ((1 / 4 / q : ℚ) : ℝ) := by push_cast; field_simp; linarith
  exact irrational_pi ⟨1 / 4 / q, this.symm⟩

/-- Q0: relabelling G -> 4 pi G divides both rows by 4 pi (ball V1: 4pi/3 -> 1/3; cube V2: 1/4 -> 1/(16 pi)). -/
theorem pev1_relabel_ball : (4 * π / 3) / (4 * π) = 1 / 3 := by
  field_simp [pi_pos.ne']; try ring
theorem pev1_relabel_cube : (1 / 4 : ℝ) / (4 * π) = 1 / (16 * π) := by
  field_simp [pi_pos.ne']; try ring

/-- T2: (3/(8 pi)) * 0.685 > 0.01. -/
theorem pev1_T2 : (3 / (8 * π)) * (685 / 1000 : ℝ) > 1 / 100 := by
  have h := pi_lt_four
  have hp := pi_pos
  rw [gt_iff_lt, div_mul_eq_mul_div, lt_div_iff₀ (by positivity)]
  nlinarith
