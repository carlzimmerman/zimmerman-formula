import Mathlib
/-! ISO1 (criteria frozen 9ab7988636). kappa = 1/2 and 5.41 FITTED. Adopts nothing. -/
open Real

/-- F1: reaching speed c from rest over distance L at constant a means c^2 = 2 a L, so a = c^2 / (2 L). -/
theorem iso1_F1 (a c L : ℝ) (hL : L ≠ 0) (h : c ^ 2 = 2 * a * L) : a = c ^ 2 / (2 * L) := by
  rw [h]; field_simp

/-- with f = 1/2 and lambda = q pi (any rational q), kappa^2 = q pi / 4 is never 1/4. -/
theorem iso1_half_odd (q : ℚ) : (1 / 4 : ℝ) * ((q : ℝ) * π) ≠ 1 / 4 := by
  intro h
  have h1 : (q : ℝ) * π = 1 := by linarith
  have hq : (q : ℝ) ≠ 0 := by rintro h0; rw [h0] at h1; norm_num at h1
  have : π = ((1 / q : ℚ) : ℝ) := by push_cast; field_simp; linarith
  exact irrational_pi ⟨1 / q, this.symm⟩

/-- per-steradian Poisson: (4 pi) / (4 pi) = 1 (the convention that yields lambda = 1). -/
theorem iso1_steradian : (4 * π) / (4 * π) = 1 := by
  field_simp [pi_pos.ne']
