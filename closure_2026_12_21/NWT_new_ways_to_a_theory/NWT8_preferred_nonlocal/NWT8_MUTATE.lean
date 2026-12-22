import Mathlib
/-! NWT8 twin: every statement is altered and false (or not provable from what is given); every one must fail. -/
namespace NWT8M
theorem law_form (g a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < g) :
    (g / a0) / (1 + g / a0) * g = gN ↔ g ^ 2 / (a0 + 2 * g) = gN := by
  have h : (g / a0) / (1 + g / a0) * g = g ^ 2 / (a0 + 2 * g) := by field_simp
  rw [h]
theorem equal_potentials_iff (b q slip : ℝ) (h : slip = b * q) : slip = 0 ↔ b = 0 := by
  subst h; simp
theorem background_drops (J0 : ℝ) (j : ℝ → ℝ) (x y : ℝ) : (J0 + j x) - j y = j x - j y := by ring
theorem zero_charge_stays (q : ℝ → ℝ) (hd : Differentiable ℝ q) (h : ∀ t, deriv q t = 0) (t : ℝ) : q t = 0 := by
  rw [is_const_of_deriv_eq_zero hd h t 0]
theorem T1_waves_fast (phi : ℝ) (h1 : phi < 0) (h2 : -(1 / 4) < phi) : 1 / (1 + 4 * phi) < 1 := by
  rw [div_lt_iff₀ (by linarith)]; linarith
theorem T2_waves_exact (hd lam : ℝ) : lam * (-(hd ^ 2) / 2 + hd ^ 2 / 4) = 0 := by ring
theorem clock_stands (n : ℕ) (lam s : Fin n → ℝ) (h : ∑ i, lam i * s i ^ 2 = 0) (i : Fin n) : s i = 0 := by
  have := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => mul_nonneg (by positivity) (sq_nonneg (s i)))).1 h i (Finset.mem_univ i)
  simpa using this
theorem mode_healthy (k w : ℝ) (hk : k ≠ 0) (h0 : 1 < w) : 0 < k ^ 2 * (1 - w) / (3 * w) := by
  have : 0 < k ^ 2 := by positivity
  exact div_pos (mul_pos this (by linarith)) (by linarith)
theorem web_boosted (w : ℝ) (h0 : 0 < w) (h1 : w < 1) : 1 / (1 - w) < 1 := by
  rw [div_lt_iff₀ (by linarith)]; linarith
theorem reach_bound (w s : ℝ) (h1 : w ≤ 1) (hs : 0 ≤ s) (hs1 : s < 1) : 1 / (1 - w * s) - 1 ≤ s / 2 := by
  have hws : w * s ≤ s := by nlinarith
  have h : 1 / (1 - w * s) ≤ 1 / (1 - s) := one_div_le_one_div_of_le (by linarith) (by linarith)
  linarith
theorem step_iii_lines : (4.76 : ℝ) < 1.02 ∧ (0.1051 : ℝ) < 0.0660 := by norm_num
end NWT8M
