import Mathlib
/-! NWT8: exact steps for a nonlocal law on a rest frame. Lean certifies that conclusions follow from the premises, not the premises. -/
namespace NWT8

/-- mu(x) = x/(1+x) with x = g/a0 is the law g^2/(a0+g) = gN. -/
theorem law_form (g a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < g) :
    (g / a0) / (1 + g / a0) * g = gN ↔ g ^ 2 / (a0 + g) = gN := by
  have h1 : a0 + g ≠ 0 := by positivity
  have h : (g / a0) / (1 + g / a0) * g = g ^ 2 / (a0 + g) := by field_simp
  rw [h]

/-- Lap(Phi - Psi) = b q (sympy B2). Where the law acts (q ≠ 0), no slip needs b = 0. -/
theorem equal_potentials_iff (b q slip : ℝ) (hq : q ≠ 0) (h : slip = b * q) : slip = 0 ↔ b = 0 := by
  subst h; simp [hq]

/-- A source equal everywhere on the slice drops out of every difference on the slice. -/
theorem background_drops (J0 : ℝ) (j : ℝ → ℝ) (x y : ℝ) : (J0 + j x) - (J0 + j y) = j x - j y := by ring

/-- T0: a charge carried along the flow that starts at zero stays zero. -/
theorem zero_charge_stays (q : ℝ → ℝ) (hd : Differentiable ℝ q) (h : ∀ t, deriv q t = 0) (h0 : q 0 = 0) (t : ℝ) : q t = 0 := by
  rw [is_const_of_deriv_eq_zero hd h t 0, h0]

/-- T1: with a negative law potential phi, waves outrun light: 1/(1 + 4 phi) > 1. -/
theorem T1_waves_fast (phi : ℝ) (h1 : phi < 0) (h2 : -(1 / 4) < phi) : 1 < 1 / (1 + 4 * phi) := by
  rw [lt_div_iff₀ (by linarith)]; linarith

/-- T2: the shear term cancels the wave term exactly. -/
theorem T2_waves_exact (hd lam : ℝ) : lam * (-(hd ^ 2) / 2 + (hd ^ 2 / 4 + hd ^ 2 / 4)) = 0 := by ring

/-- T2's clock: positive weights and vanishing shear energy force zero shear, so the clock stands. -/
theorem clock_stands (n : ℕ) (lam s : Fin n → ℝ) (hl : ∀ i, 0 < lam i) (h : ∑ i, lam i * s i ^ 2 = 0) (i : Fin n) : s i = 0 := by
  have := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => mul_nonneg (hl i).le (sq_nonneg (s i)))).1 h i (Finset.mem_univ i)
  rcases mul_eq_zero.1 this with h1 | h1
  · exact absurd h1 (hl i).ne'
  · exact pow_eq_zero_iff (two_ne_zero) |>.1 h1

/-- The extra mode has a positive squared frequency for 0 < w < 1. -/
theorem mode_healthy (k w : ℝ) (hk : k ≠ 0) (h0 : 0 < w) (h1 : w < 1) : 0 < k ^ 2 * (1 - w) / (3 * w) := by
  have : 0 < k ^ 2 := by positivity
  exact div_pos (mul_pos this (by linarith)) (by linarith)

/-- Without a finite reach every growing wave feels more pull. -/
theorem web_boosted (w : ℝ) (h0 : 0 < w) (h1 : w < 1) : 1 < 1 / (1 - w) := by
  rw [lt_div_iff₀ (by linarith)]; linarith

/-- T3: the extra pull on a wave is at most s/(1-s), s the squared reach factor, whatever the law's slope. -/
theorem reach_bound (w s : ℝ) (h1 : w ≤ 1) (hs : 0 ≤ s) (hs1 : s < 1) : 1 / (1 - w * s) - 1 ≤ s / (1 - s) := by
  have hws : w * s ≤ s := by nlinarith
  have h : 1 / (1 - w * s) ≤ 1 / (1 - s) := one_div_le_one_div_of_le (by linarith) (by linarith)
  have e : s / (1 - s) = 1 / (1 - s) - 1 := by
    have : (1 - s) ≠ 0 := by linarith
    field_simp; ring
  rw [e]; linarith

/-- The two numbers of step (iii), growth at z = 2 and G10a, each footing (computed / read). -/
theorem step_iii_lines : (1.02 : ℝ) < 4.76 ∧ (1.02 : ℝ) < 5.40 ∧ (0.0660 : ℝ) < 0.1051 ∧ (0.0660 : ℝ) < 0.1199 := by norm_num

end NWT8
#print axioms NWT8.law_form
#print axioms NWT8.equal_potentials_iff
#print axioms NWT8.background_drops
#print axioms NWT8.zero_charge_stays
#print axioms NWT8.T1_waves_fast
#print axioms NWT8.T2_waves_exact
#print axioms NWT8.clock_stands
#print axioms NWT8.mode_healthy
#print axioms NWT8.web_boosted
#print axioms NWT8.reach_bound
#print axioms NWT8.step_iii_lines
