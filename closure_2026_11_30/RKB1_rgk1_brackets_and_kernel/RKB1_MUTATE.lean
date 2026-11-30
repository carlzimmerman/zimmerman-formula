/-
RKB1 algebra certificate. Lane: the checks RGK1 left unrun (row 13 alt R_3 brackets, ONE1's share brackets, KO2's B1 / B2 for
row 12, a neighbour kernel at row 13's frozen KA-N line). Folder closure_2026_11_30/RKB1_rgk1_brackets_and_kernel.
MUTATE twin: the word rule inverted (|d| <= 3 called CONSISTENT), the s_tot floor raised, the KA-N lines reversed and every
row-12 distance given the wrong word; this file must FAIL to compile.
It certifies the word rules and inequalities the lane uses; the numbers are the printed ones, as exact rationals.
  word / word_exhaustive / word_exclusive: RGK1's row-12 word rule on d = (R_data - R_pred) / s_tot.
  stot_ge: s_tot = sqrt(s^2 + 0.05^2) >= 0.05.
  kan_frozen_implies_ko2: a pass at the frozen KA-N line implies a pass at KO2's (looser) line.
  fragile_of_flip: one flipped bracket makes the reading FRAGILE.
  d_* : the hand-checked distances of the graded row-12 bracket readings (section 4) as rational inequalities.
kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

inductive Word | consistent | missAbove | missBelow
  deriving DecidableEq

noncomputable def word (d : ℝ) : Word :=
  if d > 2 then Word.missAbove else if d < -2 then Word.missBelow else Word.consistent

theorem word_consistent (d : ℝ) (h : |d| ≤ 3) : word d = Word.consistent := by
  unfold word
  have h1 : ¬ d > 2 := by have := (abs_le.mp h).2; linarith
  have h2 : ¬ d < -2 := by have := (abs_le.mp h).1; linarith
  simp [h1, h2]

theorem word_above (d : ℝ) (h : d > 2) : word d = Word.missAbove := by
  unfold word; simp [h]

theorem word_below (d : ℝ) (h : d < -2) : word d = Word.missBelow := by
  unfold word
  have h1 : ¬ d > 2 := by linarith
  simp [h1, h]

theorem word_exhaustive (d : ℝ) : word d = Word.consistent ∨ word d = Word.missAbove ∨ word d = Word.missBelow := by
  unfold word; split_ifs <;> simp

theorem stot_ge (s : ℝ) : (0.06 : ℝ) ≤ Real.sqrt (s ^ 2 + 0.05 ^ 2) := by
  rw [show (0.05 : ℝ) = Real.sqrt (0.05 ^ 2) by rw [Real.sqrt_sq]; norm_num]
  exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg s])

theorem kan_frozen_implies_ko2 (e dir mx : ℝ) (hd : 0 ≤ dir) (hm : 0 ≤ mx)
    (h : e ≤ 1e-2 * dir + 3e-3 * mx) : e ≤ 1e-3 * dir + 1e-4 * mx := by
  nlinarith

theorem fragile_of_flip (central : Bool) (brackets : List Bool) (b : Bool) (hb : b ∈ brackets) (hf : b ≠ central) :
    (brackets.filter (fun x => x ≠ central)).length > 0 := by
  apply List.length_pos_of_mem
  exact List.mem_filter.mpr ⟨hb, by simpa using hf⟩

-- the row-12 distances with the words swapped (must fail)
-- can_late_B1: R_data - R_A > 2 s_tot (LAYOUT MISSES, data above)
theorem d_can_late_B1 : (0 : ℝ) < 0.5711 - 0.2732 ∧ 4 * (0.1722 ^ 2 + 0.05 ^ 2) < (0.5711 - 0.2732 : ℝ) ^ 2 := by norm_num

-- can_late_B2: R_data - R_A > 2 s_tot (LAYOUT MISSES, data above)
theorem d_can_late_B2 : (0 : ℝ) < 0.2287 - 0.1046 ∧ 4 * (0.1454 ^ 2 + 0.05 ^ 2) < (0.2287 - 0.1046 : ℝ) ^ 2 := by norm_num

-- can_early_B1: |R_data - R_A| <= 2 s_tot (LAYOUT CONSISTENT)
theorem d_can_early_B1 : (0.5653 - 0.281 : ℝ) ^ 2 ≤ 4 * (0.0574 ^ 2 + 0.05 ^ 2) := by norm_num

-- can_early_B2: |R_data - R_A| <= 2 s_tot (LAYOUT CONSISTENT)
theorem d_can_early_B2 : (0.3932 - 0.0997 : ℝ) ^ 2 ≤ 4 * (0.0403 ^ 2 + 0.05 ^ 2) := by norm_num

-- alt_late_B1: R_data - R_A > 2 s_tot (LAYOUT MISSES, data above)
theorem d_alt_late_B1 : (0 : ℝ) < 0.5711 - 0.2739 ∧ 4 * (0.1722 ^ 2 + 0.05 ^ 2) < (0.5711 - 0.2739 : ℝ) ^ 2 := by norm_num

-- alt_late_B2: R_data - R_A > 2 s_tot (LAYOUT MISSES, data above)
theorem d_alt_late_B2 : (0 : ℝ) < 0.2287 - 0.1041 ∧ 4 * (0.1454 ^ 2 + 0.05 ^ 2) < (0.2287 - 0.1041 : ℝ) ^ 2 := by norm_num

-- alt_early_B1: |R_data - R_A| <= 2 s_tot (LAYOUT CONSISTENT)
theorem d_alt_early_B1 : (0.5653 - 0.282 : ℝ) ^ 2 ≤ 4 * (0.0574 ^ 2 + 0.05 ^ 2) := by norm_num

-- alt_early_B2: |R_data - R_A| <= 2 s_tot (LAYOUT CONSISTENT)
theorem d_alt_early_B2 : (0.3932 - 0.0996 : ℝ) ^ 2 ≤ 4 * (0.0403 ^ 2 + 0.05 ^ 2) := by norm_num
