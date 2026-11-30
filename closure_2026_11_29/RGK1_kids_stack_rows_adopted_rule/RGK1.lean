/-
RGK1: Lean statements for the algebra of lane RGK1_kids_stack_rows_adopted_rule
(closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule: rgk1_layout_eval.py, rgk1_ko2_grade.py, rgk1_one1.py,
FROZEN_CRITERIA.md, AMENDMENT_A1.md) and of the parts of XJ1's layout it evaluates (xj1_lens3.py's profile_E; not
touched). They certify the algebra, not the physics, and no number or label of the lane. Radii x in
r_M = sqrt(G M / a0), masses in M. TEST lane; adopts nothing.

  dmph_deriv          : Mph(x) = sqrt(1/4 + x^2) - 1/2 has derivative dMph = x / sqrt(1/4 + x^2) (pieces' first piece).
  dnfw_deriv          : m_nfw(y) = ln(1 + y) - y / (1 + y) has derivative dm_nfw = y / (1 + y)^2 (y > 0).
  dCR_deriv           : C_R(x) = X m_nfw(x / x_s) / m_t has derivative X dm_nfw(x / x_s) / x_s / m_t (pieces' dCR).
  mph_at_cap          : Mph(x_t) = X at x_t = sqrt(X (X + 1)) (the law's piece ends at min(x_set, x_t)).
  mode0_reference_total: mode 0: C_R(x_ta) = X m_nfw(min(x_ta, x_ta) / x_s) / m_t = X with m_t = m_nfw(x_ta / x_s).
  mode1_junction      : mode 1: with t = (X - C_in) / (X - C_R(x_set)), the outside piece equals C_in at x_set and X
                        where C_R = X (KA-L2's cold mass X at r_ta).
  mode2_total         : mode 2 (x_set at x_ta): law(x_ta) + (X - C_in) min(x_ta, x_ta) / x_ta = X when law(x_ta) = C_in.
  unit_halo_split     : the unit-mass halo's baryon point f_b = 1 / (1 + X) and cold part 1 - f_b = X / (1 + X) sum to 1
                        and f_b + X f_b = 1 (X >= 0).
  point_annulus       : the point mass's kernel 2 ln(rho / delta) - 1 differenced between r1 and r2 (both beyond delta)
                        is 2 ln(r2 / r1) (the line kk = 2 log(r2 / r1)).
  bilinear_weights    : corners' four weights (1-a)(1-b), a(1-b), (1-a)b, ab are >= 0 for a, b in [0, 1] and sum to 1.
  s_tot_bounds        : s_tot = sqrt(s_jk^2 + 0.05^2) satisfies s_tot >= s_jk, s_tot >= 0.05 and s_tot > 0 (s_jk >= 0).
  ko2_word_lines      : with d = (R_data - R_pred) / s_tot and s_tot > 0: |d| <= 2 iff |R_data - R_pred| <= 2 s_tot;
                        d > 2 iff R_data - R_pred > 2 s_tot; d < -2 iff R_data - R_pred < -2 s_tot (the sign of d is
                        the sign of R_data - R_pred).
  ko2_word_exhaustive : every d is in one of LAYOUT CONSISTENT (|d| <= 2), MISSES (data above) (d > 2) or MISSES (data
                        below) (d < -2).
  kan_lines           : passing KA-N's frozen line |e| <= 1e-3 |direct| + 1e-4 max implies passing KO2's line
                        |e| <= 0.01 |direct| + 0.003 max (max >= 0; |direct| <= max is not needed).
  gk1_line            : ONE1's G-K1 line |z| <= 2 with z = diff / sigma is |diff| <= 2 sigma (sigma > 0).

kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
-/
import Mathlib

namespace RGK1

theorem dmph_deriv (x : ℝ) :
    HasDerivAt (fun s => Real.sqrt (1 / 4 + s ^ 2) - 1 / 2) (x / Real.sqrt (1 / 4 + x ^ 2)) x := by
  have hp : 0 < 1 / 4 + x ^ 2 := by positivity
  have h1 : HasDerivAt (fun s => 1 / 4 + s ^ 2) (2 * x) x := by
    simpa using (hasDerivAt_pow 2 x).const_add (1 / 4)
  have h2 := (h1.sqrt hp.ne').sub_const (1 / 2)
  exact h2.congr_deriv (by rw [mul_div_mul_left _ _ two_ne_zero])

theorem dnfw_deriv (y : ℝ) (hy : 0 < y) :
    HasDerivAt (fun s => Real.log (1 + s) - s / (1 + s)) (y / (1 + y) ^ 2) y := by
  have h1 : 0 < 1 + y := by linarith
  have ha : HasDerivAt (fun s => Real.log (1 + s)) (1 / (1 + y)) y := by
    have := ((hasDerivAt_id y).const_add 1).log h1.ne'
    simpa using this
  have hb : HasDerivAt (fun s => s / (1 + s)) ((1 * (1 + y) - y * 1) / (1 + y) ^ 2) y :=
    (hasDerivAt_id y).div ((hasDerivAt_id y).const_add 1) h1.ne'
  exact (ha.sub hb).congr_deriv (by field_simp; ring)

theorem dCR_deriv (X xs mt x : ℝ) (hxs : 0 < xs) (hx : 0 < x) (hmt : mt ≠ 0) :
    HasDerivAt (fun s => X * (Real.log (1 + s / xs) - s / xs / (1 + s / xs)) / mt)
      (X * ((x / xs) / (1 + x / xs) ^ 2) / xs / mt) x := by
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

theorem mph_at_cap (X : ℝ) (hX : 0 ≤ X) : Real.sqrt (1 / 4 + Real.sqrt (X * (X + 1)) ^ 2) - 1 / 2 = X := by
  have hp : 0 ≤ X * (X + 1) := by positivity
  have e : 1 / 4 + Real.sqrt (X * (X + 1)) ^ 2 = (X + 1 / 2) ^ 2 := by rw [Real.sq_sqrt hp]; ring
  rw [e, Real.sqrt_sq (by linarith)]; ring

theorem mode0_reference_total (m : ℝ → ℝ) (X xs xta : ℝ) (h : m (xta / xs) ≠ 0) :
    X * m (min xta xta / xs) / m (xta / xs) = X := by
  rw [min_self]; field_simp

theorem mode1_junction (X Cin CRs CRta : ℝ) (h : X - CRs ≠ 0) (hta : CRta = X) :
    Cin + (X - Cin) / (X - CRs) * (CRs - CRs) = Cin ∧ Cin + (X - Cin) / (X - CRs) * (CRta - CRs) = X := by
  constructor
  · ring
  · rw [hta, div_mul_cancel₀ _ h]; ring

theorem mode2_total (X Cin lawta xta : ℝ) (hx : xta ≠ 0) (h : lawta = Cin) :
    lawta + (X - Cin) * min xta xta / xta = X := by
  rw [min_self, h, mul_div_cancel_right₀ _ hx]; ring

theorem unit_halo_split (X : ℝ) (hX : 0 ≤ X) :
    1 / (1 + X) + X * (1 / (1 + X)) = 1 ∧ 1 - 1 / (1 + X) = X / (1 + X) := by
  have h : (1 + X) ≠ 0 := by positivity
  constructor
  · field_simp
  · field_simp
    ring

theorem point_annulus (r1 r2 dl : ℝ) (h1 : 0 < r1) (h2 : 0 < r2) (hd : 0 < dl) :
    (2 * Real.log (r2 / dl) - 1) - (2 * Real.log (r1 / dl) - 1) = 2 * Real.log (r2 / r1) := by
  rw [Real.log_div h2.ne' hd.ne', Real.log_div h1.ne' hd.ne', Real.log_div h2.ne' h1.ne']
  ring

theorem bilinear_weights (a b : ℝ) (ha0 : 0 ≤ a) (ha1 : a ≤ 1) (hb0 : 0 ≤ b) (hb1 : b ≤ 1) :
    (1 - a) * (1 - b) + a * (1 - b) + (1 - a) * b + a * b = 1 ∧
      0 ≤ (1 - a) * (1 - b) ∧ 0 ≤ a * (1 - b) ∧ 0 ≤ (1 - a) * b ∧ 0 ≤ a * b := by
  have a' : 0 ≤ 1 - a := by linarith
  have b' : 0 ≤ 1 - b := by linarith
  refine ⟨by ring, ?_, ?_, ?_, ?_⟩ <;> apply mul_nonneg <;> assumption

theorem s_tot_bounds (sj : ℝ) (h : 0 ≤ sj) :
    sj ≤ Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) ∧ 5 / 100 ≤ Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) ∧
      0 < Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) := by
  refine ⟨?_, ?_, Real.sqrt_pos.mpr (by positivity)⟩
  · calc sj = Real.sqrt (sj ^ 2) := (Real.sqrt_sq h).symm
      _ ≤ Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) := Real.sqrt_le_sqrt (le_add_of_nonneg_right (by positivity))
  · calc (5 / 100 : ℝ) = Real.sqrt ((5 / 100) ^ 2) := (Real.sqrt_sq (by norm_num)).symm
      _ ≤ Real.sqrt (sj ^ 2 + (5 / 100) ^ 2) := Real.sqrt_le_sqrt (le_add_of_nonneg_left (sq_nonneg sj))

theorem ko2_word_lines (Rd Rp s : ℝ) (hs : 0 < s) :
    (|(Rd - Rp) / s| ≤ 2 ↔ |Rd - Rp| ≤ 2 * s) ∧ (2 < (Rd - Rp) / s ↔ 2 * s < Rd - Rp) ∧
      ((Rd - Rp) / s < -2 ↔ Rd - Rp < -2 * s) := by
  refine ⟨?_, ?_, ?_⟩
  · rw [abs_div, abs_of_pos hs, div_le_iff₀ hs]
  · rw [lt_div_iff₀ hs]
  · rw [div_lt_iff₀ hs]

theorem ko2_word_exhaustive (d : ℝ) : |d| ≤ 2 ∨ 2 < d ∨ d < -2 := by
  rcases le_or_gt (|d|) 2 with h | h
  · exact Or.inl h
  · right
    rcases lt_abs.mp h with h1 | h1
    · exact Or.inl h1
    · exact Or.inr (by linarith)

theorem kan_lines (e D M : ℝ) (hM : 0 ≤ M) :
    |e| ≤ 1 / 1000 * |D| + 1 / 10000 * M → |e| ≤ 1 / 100 * |D| + 3 / 1000 * M := by
  intro h
  have := abs_nonneg D
  linarith

theorem gk1_line (diff σ : ℝ) (hs : 0 < σ) : |diff / σ| ≤ 2 ↔ |diff| ≤ 2 * σ := by
  rw [abs_div, abs_of_pos hs, div_le_iff₀ hs]

end RGK1

-- kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
