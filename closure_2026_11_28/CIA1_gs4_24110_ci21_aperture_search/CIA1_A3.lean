/-
CIA1_A3: Lean statements for the rules and the arithmetic of amendment A3 (1c02fb6c2d) and of the numbers its run printed
(d16b9da837). They certify logic and arithmetic, not the physics, not the data, and no label's meaning.

  tense_iff_outside, not_tense_inside : the 2 sigma wording rule, 2 s < |Delta|, as two one-sided statements.
  floor_forces                        : with the FLOOR rule a FLOOR row is worded in tension whatever the sigma rule says.
  floor_rivals                        : both rival rows ask less speed than the stars alone give, at either stellar mass.
  framework_floor                     : of the framework rows only constant a0, alt footing, higher stellar mass is FLOOR.
  lref_speed                          : a dark fraction of 0.56 at V_c 206 asks the baryons for 136.6 to 136.7 km/s.
  lref_asks_less                      : the reference always asks less than the zero-acceleration row.
  baryons_of_dark_fraction            : 1 - V_bar^2 / V_c^2 = f gives V_bar^2 = (1 - f) V_c^2.
  dark_neg_of_overshoot               : if the baryons alone exceed the measured speed, the dark fraction left is negative.
  geometry_check                      : 144.7 km/s at V_c 206 is a dark fraction between 0.50 and 0.51.
  count_*                             : the per-reading tension counts add to the totals over 72 branch-readings.
  nearest_*                           : the nearest-row counts add to 72, and to 12 in each reading.
  dark_left_below_ref, mstar_needed_below_published : 0.39 < 0.56; 10.57 < 10.76 and 10.89.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace CIA1A3

def tense (D s : ℝ) : Prop := 2 * s < |D|
def floor (vreq vstar : ℝ) : Prop := vreq ≤ vstar

theorem tense_iff_outside (D s : ℝ) : tense D s ↔ (2 * s < D ∨ 2 * s < -D) := by
  unfold tense
  exact lt_abs

theorem not_tense_inside (D s : ℝ) (h1 : -(2 * s) ≤ D) (h2 : D ≤ 2 * s) : ¬ tense D s := by
  unfold tense
  rw [not_lt]
  exact abs_le.mpr ⟨h1, h2⟩

theorem floor_forces (D s vreq vstar : ℝ) (h : floor vreq vstar) : floor vreq vstar ∨ tense D s := Or.inl h

theorem floor_rivals : floor 130.6 144.7 ∧ floor 133.5 144.7 ∧ floor 122.9 144.7 ∧ floor 125.8 144.7
    ∧ floor 130.6 168.0 ∧ floor 133.5 168.0 := by
  unfold floor
  norm_num

theorem framework_floor : ¬ floor 175.1 168.0 ∧ ¬ floor 169.4 168.0 ∧ ¬ floor 171.1 168.0 ∧ floor 165.1 168.0
    ∧ ¬ floor 165.1 144.7 := by
  unfold floor
  norm_num

theorem lref_speed : (136.6 : ℝ) ^ 2 ≤ (1 - 0.56) * 206 ^ 2 ∧ (1 - 0.56) * (206 : ℝ) ^ 2 ≤ 136.7 ^ 2 := by
  constructor <;> norm_num

theorem lref_asks_less (Vc2 : ℝ) (hc : 0 < Vc2) : (1 - 0.56) * Vc2 < Vc2 := by nlinarith

theorem baryons_of_dark_fraction (Vb2 Vc2 f : ℝ) (hc : Vc2 ≠ 0) (h : 1 - Vb2 / Vc2 = f) : Vb2 = (1 - f) * Vc2 := by
  have h1 : Vb2 / Vc2 = 1 - f := by linarith
  exact (div_eq_iff hc).mp h1

theorem dark_neg_of_overshoot (Vb2 Vc2 : ℝ) (hc : 0 < Vc2) (h : Vc2 < Vb2) : 1 - Vb2 / Vc2 < 0 := by
  have h1 : 1 < Vb2 / Vc2 := (one_lt_div hc).mpr h
  linarith

theorem geometry_check : 0.50 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 144.7 ^ 2 ∧ (206 : ℝ) ^ 2 - 144.7 ^ 2 ≤ 0.51 * 206 ^ 2 := by
  constructor <;> norm_num

theorem count_branches : (6 * 12 = 72) := by norm_num

theorem count_fdesi : (0 + 0 + 0 + 0 + 1 + 5 = 6) := by norm_num

theorem count_fflat : (0 + 0 + 1 + 0 + 2 + 6 = 9) ∧ (3 + 3 + 3 + 3 + 4 + 7 = 23) := by norm_num

theorem count_rh : (8 + 7 + 10 + 8 + 11 + 12 = 56) ∧ (12 + 12 + 12 + 12 + 12 + 12 = 72) := by norm_num

theorem count_lfb : (7 + 6 + 9 + 8 + 11 + 12 = 53) := by norm_num

theorem count_lref : (6 + 2 + 8 + 4 + 10 + 12 = 42) := by norm_num

theorem nearest_registered : (10 + 10 + 11 + 11 + 12 + 12 = 66) ∧ (2 + 2 + 1 + 1 + 0 + 0 = 6) ∧ (66 + 6 = 72) := by norm_num

theorem nearest_all : (6 + 6 + 10 + 9 + 10 + 12 = 53) ∧ (4 + 4 + 1 + 2 + 2 + 0 = 13) ∧ (2 + 2 + 1 + 1 + 0 + 0 = 6)
    ∧ (53 + 13 + 6 = 72) := by norm_num

theorem dark_left_below_ref : (0.39 : ℝ) < 0.56 := by norm_num

theorem mstar_needed_below_published : (10.57 : ℝ) < 10.76 ∧ (10.57 : ℝ) < 10.89 := by constructor <;> norm_num

end CIA1A3
