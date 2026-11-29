/-
CSK1 algebra certificate (2026-11-21). Lane closure_2026_11_21/CSK1_caustic_count_key (script csk1_grade.py).

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

Certifies the window algebra behind the statistic r_k and the edge comparisons on the numbers RESULT.md states.
It does not certify the numbers themselves (f_k comes from XJ1's shell runs and is the script's), nor any label:
a comparison here is true of the stated decimals, not of the runs.

CONTENTS (10 theorems)
  K1  if f(0.3) >= E4 and the forest max fmax <= E1 (fmax, E1 > 0, E4 >= 0) then f(0.3) / fmax >= E4 / E1: r is the window
  K2  so r < E4 / E1 means H7 and H9 cannot both be met
  K3  E4 / E1: 1.3905 < 1.004 / 0.722 < 1.3906 (canonical) and 1.4482 < 1.050 / 0.725 < 1.4483 (alt)
  K4  H9 edge comparisons, k = 2 and 3: 0.6778, 0.5309 < 1.004 (canonical); 0.6777, 0.5307 < 1.050 (alt)
  K5  H7 comparisons, k = 2 and 3 (lenient and strict masses): 0.6528, 0.6541, 0.4918, 0.4942 <= 0.722;
      0.6527, 0.6540, 0.4916, 0.4940 <= 0.725
  K6  H8rc: 0.391 <= 0.6328, 0.4642 (k = 2, 3); 0.3725, 0.3135 < 0.391 (k = 4, 5)
  K7  k = 1 (f = 1): 0.722 < 1 and 0.725 < 1 (H7), 1 < 1.004 and 1 < 1.050 (H9)
  K8  the printed r_k lie below the window: 1.0382, 1.0794, 1.0796 < 1.3905
  K9  the ALREADY CLOSED test: r_k / 0.847 - 1 > 0.05 for r_k = 1.0382, 1.0794, 1.0796
  K10 KA2: SLR2b's dead key, 0.847 < 1.3905: no window
-/
import Mathlib

namespace CSK1

/-- K1. Meeting both edges forces the ratio statistic up to E4 / E1. -/
theorem K1_window (f03 fmax E4 E1 : ℝ) (hf : 0 < fmax) (hE1 : 0 < E1) (hE4 : 0 ≤ E4) (h9 : E4 ≤ f03)
    (h7 : fmax ≤ E1) : E4 / E1 ≤ f03 / fmax := by
  rw [div_le_div_iff₀ hE1 hf]
  nlinarith [mul_le_mul_of_nonneg_left h7 hE4, mul_le_mul_of_nonneg_right h9 hE1.le]

/-- K2. Below the window, H7 and H9 cannot both hold. -/
theorem K2_no_window (f03 fmax E4 E1 : ℝ) (hf : 0 < fmax) (hE1 : 0 < E1) (hE4 : 0 ≤ E4) (hr : f03 / fmax < E4 / E1) :
    ¬ (E4 ≤ f03 ∧ fmax ≤ E1) := by
  rintro ⟨h9, h7⟩
  exact absurd (K1_window f03 fmax E4 E1 hf hE1 hE4 h9 h7) (not_le.mpr hr)

/-- K3. The window E4 / E1 on each footing. -/
theorem K3_edges :
    (1.3905 < (1.004:ℝ) / 0.722 ∧ (1.004:ℝ) / 0.722 < 1.3906) ∧
    (1.4482 < (1.050:ℝ) / 0.725 ∧ (1.050:ℝ) / 0.725 < 1.4483) := by
  norm_num

/-- K4. H9: the stated minima at z 0.3 fall short of E4. -/
theorem K4_h9 :
    (0.6778:ℝ) < 1.004 ∧ (0.5309:ℝ) < 1.004 ∧ (0.6777:ℝ) < 1.050 ∧ (0.5307:ℝ) < 1.050 := by
  norm_num

/-- K5. H7: the stated forest maxima are within E1. -/
theorem K5_h7 :
    (0.6528:ℝ) ≤ 0.722 ∧ (0.6541:ℝ) ≤ 0.722 ∧ (0.4918:ℝ) ≤ 0.722 ∧ (0.4942:ℝ) ≤ 0.722 ∧
    (0.6527:ℝ) ≤ 0.725 ∧ (0.6540:ℝ) ≤ 0.725 ∧ (0.4916:ℝ) ≤ 0.725 ∧ (0.4940:ℝ) ≤ 0.725 := by
  norm_num

/-- K6. H8rc: k = 2, 3 meet 0.391; k = 4, 5 fall short. -/
theorem K6_h8rc :
    (0.391:ℝ) ≤ 0.6328 ∧ (0.391:ℝ) ≤ 0.4642 ∧ (0.3725:ℝ) < 0.391 ∧ (0.3135:ℝ) < 0.391 := by
  norm_num

/-- K7. The fold itself (k = 1, f = 1) exceeds E1 and misses E4. -/
theorem K7_fold :
    (0.722:ℝ) < 1 ∧ (0.725:ℝ) < 1 ∧ (1:ℝ) < 1.004 ∧ (1:ℝ) < 1.050 := by
  norm_num

/-- K8. The printed r_k lie below the smaller window. -/
theorem K8_r_below_window :
    (1.0382:ℝ) < 1.3905 ∧ (1.0794:ℝ) < 1.3905 ∧ (1.0796:ℝ) < 1.3905 := by
  norm_num

/-- K9. The same-surface test: r_k differs from SLR2b's 0.847 by more than 5 %. -/
theorem K9_not_already_closed :
    (0.05:ℝ) < 1.0382 / 0.847 - 1 ∧ (0.05:ℝ) < 1.0794 / 0.847 - 1 ∧ (0.05:ℝ) < 1.0796 / 0.847 - 1 := by
  norm_num

/-- K10. KA2: SLR2b's dead key has no window. -/
theorem K10_ka2_no_window : (0.847:ℝ) < 1.3905 := by
  norm_num

/-! ## MUTANTS. Each must fail. The text above this line is CSK1.lean up to `end CSK1`, unchanged. -/

/-- MUTANT of K1_window: `E4 / E1 ≤ f03 / fmax` becomes `E4 / E1 < f03 / fmax`. Same proof. Must fail. -/
theorem M_K1_window (f03 fmax E4 E1 : ℝ) (hf : 0 < fmax) (hE1 : 0 < E1) (hE4 : 0 ≤ E4) (h9 : E4 ≤ f03)
    (h7 : fmax ≤ E1) : E4 / E1 < f03 / fmax := by
  rw [div_le_div_iff₀ hE1 hf]
  nlinarith [mul_le_mul_of_nonneg_left h7 hE4, mul_le_mul_of_nonneg_right h9 hE1.le]

/-- MUTANT of K2_no_window: `¬ (E4 ≤ f03 ∧ fmax ≤ E1)` becomes `¬ (E4 ≤ f03 ∨ fmax ≤ E1)`. Same proof. Must fail. -/
theorem M_K2_no_window (f03 fmax E4 E1 : ℝ) (hf : 0 < fmax) (hE1 : 0 < E1) (hE4 : 0 ≤ E4) (hr : f03 / fmax < E4 / E1) :
    ¬ (E4 ≤ f03 ∨ fmax ≤ E1) := by
  rintro ⟨h9, h7⟩
  exact absurd (K1_window f03 fmax E4 E1 hf hE1 hE4 h9 h7) (not_le.mpr hr)

/-- MUTANT of K3_edges: `1.3905 < (1.004:ℝ) / 0.722` becomes `1.3907 < (1.004:ℝ) / 0.722`. Same proof. Must fail. -/
theorem M_K3_edges :
    (1.3907 < (1.004:ℝ) / 0.722 ∧ (1.004:ℝ) / 0.722 < 1.3906) ∧
    (1.4482 < (1.050:ℝ) / 0.725 ∧ (1.050:ℝ) / 0.725 < 1.4483) := by
  norm_num

/-- MUTANT of K4_h9: `(0.6778:ℝ) < 1.004` becomes `(1.0778:ℝ) < 1.004`. Same proof. Must fail. -/
theorem M_K4_h9 :
    (1.0778:ℝ) < 1.004 ∧ (0.5309:ℝ) < 1.004 ∧ (0.6777:ℝ) < 1.050 ∧ (0.5307:ℝ) < 1.050 := by
  norm_num

/-- MUTANT of K5_h7: `(0.6528:ℝ) ≤ 0.722` becomes `(0.7528:ℝ) ≤ 0.722`. Same proof. Must fail. -/
theorem M_K5_h7 :
    (0.7528:ℝ) ≤ 0.722 ∧ (0.6541:ℝ) ≤ 0.722 ∧ (0.4918:ℝ) ≤ 0.722 ∧ (0.4942:ℝ) ≤ 0.722 ∧
    (0.6527:ℝ) ≤ 0.725 ∧ (0.6540:ℝ) ≤ 0.725 ∧ (0.4916:ℝ) ≤ 0.725 ∧ (0.4940:ℝ) ≤ 0.725 := by
  norm_num

/-- MUTANT of K6_h8rc: `(0.3725:ℝ) < 0.391` becomes `(0.3925:ℝ) < 0.391`. Same proof. Must fail. -/
theorem M_K6_h8rc :
    (0.391:ℝ) ≤ 0.6328 ∧ (0.391:ℝ) ≤ 0.4642 ∧ (0.3925:ℝ) < 0.391 ∧ (0.3135:ℝ) < 0.391 := by
  norm_num

/-- MUTANT of K7_fold: `(1:ℝ) < 1.004` becomes `(1.005:ℝ) < 1.004`. Same proof. Must fail. -/
theorem M_K7_fold :
    (0.722:ℝ) < 1 ∧ (0.725:ℝ) < 1 ∧ (1.005:ℝ) < 1.004 ∧ (1:ℝ) < 1.050 := by
  norm_num

/-- MUTANT of K8_r_below_window: `(1.0382:ℝ) < 1.3905` becomes `(1.3982:ℝ) < 1.3905`. Same proof. Must fail. -/
theorem M_K8_r_below_window :
    (1.3982:ℝ) < 1.3905 ∧ (1.0794:ℝ) < 1.3905 ∧ (1.0796:ℝ) < 1.3905 := by
  norm_num

/-- MUTANT of K9_not_already_closed: `(0.05:ℝ) < 1.0382 / 0.847 - 1` becomes `(0.25:ℝ) < 1.0382 / 0.847 - 1`. Same proof. Must fail. -/
theorem M_K9_not_already_closed :
    (0.25:ℝ) < 1.0382 / 0.847 - 1 ∧ (0.05:ℝ) < 1.0794 / 0.847 - 1 ∧ (0.05:ℝ) < 1.0796 / 0.847 - 1 := by
  norm_num

/-- MUTANT of K10_ka2_no_window: `(0.847:ℝ) < 1.3905` becomes `(1.847:ℝ) < 1.3905`. Same proof. Must fail. -/
theorem M_K10_ka2_no_window : (1.847:ℝ) < 1.3905 := by
  norm_num

end CSK1
