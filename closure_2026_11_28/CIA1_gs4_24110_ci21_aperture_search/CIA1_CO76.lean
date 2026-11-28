/-
CIA1_CO76: Lean statements for the CO(7-6) rule of amendment A1 (A1-8, c0d1e01665) and for the arithmetic of the numbers
that run and amendment A2 (1f6c519da2) printed. They certify logic and arithmetic, not the physics, not the data, and no
label's meaning.

  co76_confirmed            : the rule needs S/N >= 3 on both lattices; 12.78 and 12.61 meet it.
  co76_cell_above_twelve    : printed S and sigma on both lattices, in multiplied form.
  co76_raw_above_twelve     : the same cell with no continuum subtraction.
  co76_halves_above_eight   : the two halves of the window.
  confirmed_needs_both      : the label fails if either lattice reads below 3.
  p_co76                    : 0 of 980 off-source positions gives (1 + 0)/(1 + 980).
  ratio_cell                : 0.4759 / 0.2186 lies between 2.17 and 2.18.
  pub_ratio                 : the published ratio 0.63 / 0.47 lies between 1.34 and 1.35.
  cell_share                : the candidate cell, 0.2186, is between 0.46 and 0.47 of the published 0.47.
  pub_ci_below_three, pub_co_above_three : 0.47 +- 0.17 is below 3 sigma; 0.63 +- 0.17 is above.
  sides_total               : Reading D's side counts each add to 12 branches.
  overshoot_of_neg          : in a0 V_bar^2 = g_obs (V_c^2 - V_bar^2), with a0 < 0 and g_obs > 0 the baryons exceed the speed.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace CIA1CO76

def confirmed (sn1 sn2 : ℝ) : Prop := 3 ≤ sn1 ∧ 3 ≤ sn2

theorem co76_confirmed : confirmed 12.78 12.61 := by unfold confirmed; constructor <;> norm_num

theorem co76_cell_above_twelve : 12 * 0.0372 ≤ (0.4759 : ℝ) ∧ 12 * 0.0377 ≤ (0.4759 : ℝ) := by constructor <;> norm_num

theorem co76_raw_above_twelve : 12 * 0.0370 ≤ (0.4616 : ℝ) := by norm_num

theorem co76_halves_above_eight : 8 * 0.0238 ≤ (0.2077 : ℝ) ∧ 8 * 0.0246 ≤ (0.2682 : ℝ) := by constructor <;> norm_num

theorem confirmed_needs_both (a b : ℝ) (h : a < 3 ∨ b < 3) : ¬ confirmed a b := by
  rintro ⟨h1, h2⟩
  rcases h with h | h <;> linarith

def pglobal (k N : ℚ) : ℚ := (1 + k) / (1 + N)

theorem p_co76 : pglobal 0 980 = 1 / 981 := by unfold pglobal; norm_num

theorem ratio_cell : 2.17 * 0.2186 ≤ (0.4759 : ℝ) ∧ (0.4759 : ℝ) ≤ 2.18 * 0.2186 := by constructor <;> norm_num

theorem pub_ratio : 1.34 * 0.47 ≤ (0.63 : ℝ) ∧ (0.63 : ℝ) ≤ 1.35 * 0.47 := by constructor <;> norm_num

theorem cell_share : 0.46 * 0.47 ≤ (0.2186 : ℝ) ∧ (0.2186 : ℝ) ≤ 0.47 * 0.47 := by constructor <;> norm_num

theorem pub_ci_below_three : (0.47 : ℝ) < 3 * 0.17 := by norm_num

theorem pub_co_above_three : 3 * 0.17 ≤ (0.63 : ℝ) := by norm_num

theorem sides_total : (11 + 1 = 12) ∧ (12 + 0 = 12) ∧ (7 + 5 = 12) := by norm_num

theorem overshoot_of_neg (a0 gobs Vc2 Vb2 : ℝ) (h : a0 * Vb2 = gobs * (Vc2 - Vb2)) (ha : a0 < 0) (hg : 0 < gobs)
    (hv : 0 < Vb2) : Vc2 < Vb2 := by
  by_contra hc
  rw [not_lt] at hc
  have h1 : a0 * Vb2 < 0 := mul_neg_of_neg_of_pos ha hv
  have h2 : 0 ≤ gobs * (Vc2 - Vb2) := mul_nonneg hg.le (by linarith)
  linarith

end CIA1CO76
