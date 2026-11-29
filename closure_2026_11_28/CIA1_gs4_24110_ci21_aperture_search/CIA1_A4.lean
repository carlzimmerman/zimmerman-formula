/-
CIA1_A4: Lean statements for the arithmetic of amendment A4 (7b9567c305), the table that sets the sealed prediction, the two
registered LCDM numbers and the measured outcome side by side. They certify arithmetic, not the physics, not the data, and no
label's meaning.

  flux_of_mass                 : M = k S with k nonzero gives S = M / k (the conversion applied to the predictions).
  share_fdesi, share_fflat     : the framework rows' speeds, 165.1 to 175.1 of 206 km/s, leave shares between 0.27 and 0.36.
  share_lfb, share_lref, share_rh : the registered LCDM numbers leave 0.56 to 0.63; a0 proportional to H(z) 0.59 to 0.65.
  shares_do_not_overlap        : the largest framework share is below the smallest registered LCDM share.
  measured_share               : the measured baryons leave at most 0.39, below 0.56; 34 + 38 = 72 branch-readings.
  cell_inside_low              : the candidate cell's flux lies inside the predicted range at the lower stellar mass.
  wide_cell_at_top             : the literature-matched cell is above that range by less than 0.002.
  published_within_error       : the published total is above that range by less than its own error.
  above_high_range             : at the higher stellar mass every measured flux is above the predicted range,
                                 the cell by a factor of at least 2.4 and the published total by more than 2 of its errors.
  factor_ranges                : the predicted range under the two other conversions.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
-/
import Mathlib

namespace CIA1A4

theorem flux_of_mass (M k S : ℝ) (hk : k ≠ 0) (h : M = k * S) : S = M / k :=
  eq_div_of_mul_eq hk (by rw [h]; ring)

theorem share_fdesi : 0.27 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 175.1 ^ 2 ∧ (206 : ℝ) ^ 2 - 175.1 ^ 2 ≤ 0.28 * 206 ^ 2
    ∧ 0.32 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 169.4 ^ 2 ∧ (206 : ℝ) ^ 2 - 169.4 ^ 2 ≤ 0.33 * 206 ^ 2 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

theorem share_fflat : 0.31 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 171.1 ^ 2 ∧ (206 : ℝ) ^ 2 - 171.1 ^ 2 ≤ 0.32 * 206 ^ 2
    ∧ 0.35 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 165.1 ^ 2 ∧ (206 : ℝ) ^ 2 - 165.1 ^ 2 ≤ 0.36 * 206 ^ 2 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

theorem share_lfb : 0.58 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 133.5 ^ 2 ∧ (206 : ℝ) ^ 2 - 125.8 ^ 2 ≤ 0.63 * 206 ^ 2 := by
  constructor <;> norm_num

theorem share_lref : 0.56 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 136.6 ^ 2 ∧ (206 : ℝ) ^ 2 - 136.6 ^ 2 ≤ 0.57 * 206 ^ 2 := by
  constructor <;> norm_num

theorem share_rh : 0.59 * (206 : ℝ) ^ 2 ≤ 206 ^ 2 - 130.6 ^ 2 ∧ (206 : ℝ) ^ 2 - 122.9 ^ 2 ≤ 0.65 * 206 ^ 2 := by
  constructor <;> norm_num

theorem shares_do_not_overlap : (206 : ℝ) ^ 2 - 165.1 ^ 2 < 206 ^ 2 - 136.6 ^ 2 := by norm_num

theorem measured_share : (0.39 : ℝ) < 0.56 ∧ (34 + 38 = 72) := by constructor <;> norm_num

theorem cell_inside_low : (0.127 : ℝ) ≤ 0.2186 ∧ (0.2186 : ℝ) ≤ 0.359 := by constructor <;> norm_num

theorem wide_cell_at_top : (0.359 : ℝ) < 0.3604 ∧ (0.3604 : ℝ) - 0.359 < 0.002 := by constructor <;> norm_num

theorem published_within_error : (0.359 : ℝ) < 0.47 ∧ (0.47 : ℝ) - 0.359 < 0.17 := by constructor <;> norm_num

theorem above_high_range : (0.090 : ℝ) < 0.2186 ∧ 2.4 * (0.090 : ℝ) ≤ 0.2186 ∧ 5.2 * (0.090 : ℝ) ≤ 0.47
    ∧ 2 * (0.17 : ℝ) < 0.47 - 0.090 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

theorem factor_ranges : (0.200 : ℝ) ≤ 0.127 * 1.579 ∧ (0.359 : ℝ) * 1.579 ≤ 0.567
    ∧ (0.225 : ℝ) ≤ 0.127 * 1.774 ∧ (0.359 : ℝ) * 1.774 ≤ 0.637 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

end CIA1A4
