/-
RGK1 MUTATE twin: the statements of RGK1.lean, each with one false change (a sign, a factor, a constant or an
inequality direction) and the same proof script. Every theorem is false and must fail (expected: exit 1, an error
inside every theorem). TEST lane; adopts nothing. The change in each:

  dmph_deriv_mut          : factor: 2 x / sqrt(1/4 + x^2).
  dnfw_deriv_mut          : constant: power 1 in place of 2.
  dCR_deriv_mut           : factor: times x_s in place of over x_s.
  mph_at_cap_mut          : constant: x_t = sqrt(X (X + 2)).
  mode0_reference_total_mut: factor: 2 X.
  mode1_junction_mut      : constant: the total at turnaround X + C_in.
  mode2_total_mut         : constant: X + C_in.
  unit_halo_split_mut     : factor: 2 X / (1 + X).
  point_annulus_mut       : factor: the 2 dropped.
  bilinear_weights_mut    : constant: weights sum to 2.
  s_tot_bounds_mut        : constant: floor 0.1 in place of 0.05.
  ko2_word_lines_mut      : sign: + 2 s_tot for data below.
  ko2_word_exhaustive_mut : constant: -3 in place of -2.
  kan_lines_mut           : constant: 1e-4 |direct| in place of 0.01 |direct|.
  gk1_line_mut            : factor: 1 sigma in place of 2.

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace RGK1_MUTATE

theorem dmph_deriv_mut (x : ℝ) :
    HasDerivAt (fun s => Real.sqrt (1 / 4 + s ^ 2) - 1 / 2) (2 * x / Real.sqrt (1 / 4 + x ^ 2)) x := by
  have hp : 0 < 1 / 4 + x ^ 2 := by positivity
  have h1 : HasDerivAt (fun s => 1 / 4 + s ^ 2) (2 * x) x := by
    simpa using (hasDerivAt_pow 2 x).const_add (1 / 4)
  have h2 := (h1.sqrt hp.ne').sub_const (1 / 2)
  exact h2.congr_deriv (by rw [mul_div_mul_left _ _ two_ne_zero])

theorem dnfw_deriv_mut (y : ℝ) (hy : 0 < y) :
    HasDerivAt (fun s => Real.log (1 + s) - s / (1 + s)) (y / (1 + y)) y := by
  have h1 : 0 < 1 + y := by linarith
  have ha : HasDerivAt (fun s => Real.log (1 + s)) (1 / (1 + y)) y := by
    have := ((hasDerivAt_id y).const_add 1).log h1.ne'
    simpa using this
  have hb : HasDerivAt (fun s => s / (1 + s)) ((1 * (1 + y) - y * 1) / (1 + y) ^ 2) y :=
    (hasDerivAt_id y).div ((hasDerivAt_id y).const_add 1) h1.ne'
  exact (ha.sub hb).congr_deriv (by field_simp; ring)

theorem dCR_deriv_mut (X xs mt x : ℝ) (hxs : 0 < xs) (hx : 0 < x) (hmt : mt ≠ 0) :
    HasDerivAt (fun s => X * (Real.log (1 + s / xs) - s / xs / (1 + s / xs)) / mt)
      (X * ((x / xs) / (1 + x / xs) ^ 2) * xs / mt) x := by
  have hy : 0 < x / xs := div_pos hx hxs
  have h1 : 0 < 1 + x / xs := by linarith
  have ha : HasDerivAt (fun s => Real.log (1 + s)) (1 / (1 + x / xs)) (x / xs) := by
    simpa using ((hasDerivAt_id (x / xs)).const_add 1).log h1.ne'
  have hb : HasDerivAt (fun s => s / (1 + s)) ((1 * (1 + x / xs) - x / xs * 1) / (1 + x / xs) ^ 2) (x / xs) :=
    (hasDerivAt_id _).div ((hasDerivAt_id _).const_add 1) h1.ne'
  have hc : HasDerivAt (fun s => s / xs) (1 / xs) x := by
    simpa using (hasDerivAt_id x).div_const xs
  have h := (((ha.sub hb).comp x hc).const_mul X).div_const mt
  exact h.congr_deriv (by field_simp; ring)

theorem mph_at_cap_mut (X : ℝ) (hX : 0 ≤ X) : Real.sqrt (1 / 4 + Real.sqrt (X * (X + 2)) ^ 2) - 1 / 2 = X := by
  have hp : 0 ≤ X * (X + 1) := by positivity
  have e : 1 / 4 + Real.sqrt (X * (X + 1)) ^ 2 = (X + 1 / 2) ^ 2 := by rw [Real.sq_sqrt hp]; ring
  rw [e, Real.sqrt_sq (by linarith)]; ring

theorem mode0_reference_total_mut (m : ℝ → ℝ) (X xs xta : ℝ) (h : m (xta / xs) ≠ 0) :
    X * m (min xta xta / xs) / m (xta / xs) = 2 * X := by
  rw [min_self]; field_simp

theorem mode1_junction_mut (X Cin CRs CRta : ℝ) (h : X - CRs ≠ 0) (hta : CRta = X) :
    Cin + (X - Cin) / (X - CRs) * (CRs - CRs) = Cin ∧ Cin + (X - Cin) / (X - CRs) * (CRta - CRs) = X + Cin := by
  constructor
  · ring
  · rw [hta, div_mul_cancel₀ _ h]; ring

theorem mode2_total_mut (X Cin lawta xta : ℝ) (hx : xta ≠ 0) (h : lawta = Cin) :
    lawta + (X - Cin) * min xta xta / xta = X + Cin := by
  rw [min_self, h, mul_div_cancel_right₀ _ hx]; ring

theorem unit_halo_split_mut (X : ℝ) (hX : 0 ≤ X) :
    1 / (1 + X) + X * (1 / (1 + X)) = 1 ∧ 1 - 1 / (1 + X) = 2 * X / (1 + X) := by
  have h : (1 + X) ≠ 0 := by positivity
  constructor
  · field_simp
  · field_simp
    ring

theorem point_annulus_mut (r1 r2 dl : ℝ) (h1 : 0 < r1) (h2 : 0 < r2) (hd : 0 < dl) :
    (2 * Real.log (r2 / dl) - 1) - (2 * Real.log (r1 / dl) - 1) = Real.log (r2 / r1) := by
  rw [Real.log_div h2.ne' hd.ne', Real.log_div h1.ne' hd.ne', Real.log_div h2.ne' h1.ne']
  ring

theorem bilinear_weights_mut (a b : ℝ) (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    (1 - a) * (1 - b) + a * (1 - b) + (1 - a) * b + a * b = 2 ∧
      0 ≤ (1 - a) * (1 - b) ∧ 0 ≤ a * (1 - b) ∧ 0 ≤ (1 - a) * b ∧ 0 ≤ a * b := by
  have a' : 0 ≤ 1 - a := by linarith
  have b' : 0 ≤ 1 - b := by linarith
  refine ⟨by ring, ?_, ?_, ?_, ?_⟩ <;> apply mul_nonneg <;> assumption

theorem s_tot_bounds_mut (sj : ℝ) (h : 0 ≤ sj) :
    sj ≤ Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) ∧ 1 / 10 ≤ Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) ∧
      0 < Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) := by
  refine ⟨?_, ?_, Real.sqrt_pos.mpr (by positivity)⟩
  · calc sj = Real.sqrt (sj ^ 2) := (Real.sqrt_sq h).symm
      _ ≤ Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) := Real.sqrt_le_sqrt (le_add_of_nonneg_right (by positivity))
  · calc (5 / 100 : ℝ) = Real.sqrt ((5 / 100) ^ 2) := (Real.sqrt_sq (by norm_num)).symm
      _ ≤ Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) := Real.sqrt_le_sqrt (le_add_of_nonneg_left (sq_nonneg sj))

theorem ko2_word_lines_mut (Rd Rp s : ℝ) (hs : 0 < s) :
    (|(Rd - Rp) / s| ≤ 2 ↔ |Rd - Rp| ≤ 2 * s) ∧ (2 < (Rd - Rp) / s ↔ 2 * s < Rd - Rp) ∧
      ((Rd - Rp) / s < -2 ↔ Rd - Rp < 2 * s) := by
  refine ⟨?_, ?_, ?_⟩
  · rw [abs_div, abs_of_pos hs, div_le_iff₀ hs]
  · rw [lt_div_iff₀ hs]
  · rw [div_lt_iff₀ hs]

theorem ko2_word_exhaustive_mut (d : ℝ) : |d| ≤ 2 ∨ 2 < d ∨ d < -3 := by
  rcases le_or_gt (|d|) 2 with h | h
  · exact Or.inl h
  · right
    rcases lt_abs.mp h with h1 | h1
    · exact Or.inl h1
    · exact Or.inr (by linarith)

theorem kan_lines_mut (e D M : ℝ) (hM : 0 ≤ M) :
    |e| ≤ 1 / 1000 * |D| + 1 / 10000 * M → |e| ≤ 1 / 10000 * |D| + 3 / 1000 * M := by
  intro h
  have := abs_nonneg D
  linarith

theorem gk1_line_mut (diff σ : ℝ) (hs : 0 < σ) : |diff / σ| ≤ 2 ↔ |diff| ≤ σ := by
  rw [abs_div, abs_of_pos hs, div_le_iff₀ hs]

end RGK1_MUTATE

-- kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
