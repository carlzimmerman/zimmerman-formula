-- PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
/-
PA9 departure D2 MUTATION (must fail to compile): alt S2 C moved 0.2321 -> 0.1321. the words under D2 checked from the printed numbers in pa9_d2.out
(v* = 668.53 km/s canonical, 807.93 km/s alt; rounded toward the line where it matters).
Arithmetic only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
-/
import Mathlib

-- the pasted 669 km/s is within 0.1 per cent of the record's canonical v*(0); alt's s is smaller by about 0.686
theorem speeds : |(669 : ℝ) - 668.53| / 668.53 < 0.001 ∧ (0.685 : ℝ) < (669 / 807.93) ^ 2 ∧ ((669 : ℝ) / 807.93) ^ 2 < 0.687 := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num [abs_of_pos]
-- D passes T2.SPARC under S1 and S2 on both footings (rms <= 0.0660, 0.50 <= U_median <= 0.80)
theorem d_passes_d2 : (0.05556 : ℝ) ≤ 0.0660 ∧ (0.05549 : ℝ) ≤ 0.0660 ∧ (0.05586 : ℝ) ≤ 0.0660 ∧ (0.05610 : ℝ) ≤ 0.0660 ∧
    (0.50 : ℝ) ≤ 0.57 ∧ (0.50 : ℝ) ≤ 0.51 ∧ (0.57 : ℝ) ≤ 0.80 ∧ (0.51 : ℝ) ≤ 0.80 := by norm_num
-- U fails under both forms on both footings (|mean| > 0.15)
theorem u_fails_d2 : (0.15 : ℝ) < 0.6122 ∧ (0.15 : ℝ) < 0.6131 ∧ (0.15 : ℝ) < 0.6499 ∧ (0.15 : ℝ) < 0.6506 := by norm_num
-- E fails under both forms on both footings
theorem e_fails_d2 : (0.15 : ℝ) < 0.1997 ∧ (0.15 : ℝ) < 0.1954 ∧ (0.15 : ℝ) < 0.1810 ∧ (0.15 : ℝ) < 0.1775 := by norm_num
-- C fails under both forms on both footings (alt S2 no longer inside the class line)
theorem c_fails_d2 : (0.15 : ℝ) < 0.3467 ∧ (0.15 : ℝ) < 0.1764 ∧ (0.15 : ℝ) < 0.3420 ∧ (0.15 : ℝ) < 0.1321 := by norm_num
-- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
