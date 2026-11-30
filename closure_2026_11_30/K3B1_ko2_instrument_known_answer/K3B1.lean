/-
K3B1 algebra certificate. Lane: does KO2's instrument recover planted signals correctly (rule-6 check 3, row 12 early types).
Folder closure_2026_11_30/K3B1_ko2_instrument_known_answer.
It certifies the word rule, the calibration monotonicity, the familywise expectation, the frozen gate outcomes that decide
the label, and each d_cal as a rational inequality from the printed numbers (rounded against the claimed word).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
-/
import Mathlib

inductive Word | consistent | missAbove | missBelow
  deriving DecidableEq

noncomputable def word (d : ℝ) : Word :=
  if d > 2 then Word.missAbove else if d < -2 then Word.missBelow else Word.consistent

theorem word_above (d : ℝ) (h : d > 2) : word d = Word.missAbove := by
  unfold word; simp [h]

theorem word_consistent (d : ℝ) (h : |d| ≤ 2) : word d = Word.consistent := by
  unfold word
  have h1 : ¬ d > 2 := by have := (abs_le.mp h).2; linarith
  have h2 : ¬ d < -2 := by have := (abs_le.mp h).1; linarith
  simp [h1, h2]

theorem stot_ge (s : ℝ) : (0.05 : ℝ) ≤ Real.sqrt (s ^ 2 + 0.05 ^ 2) := by
  rw [show (0.05 : ℝ) = Real.sqrt (0.05 ^ 2) by rw [Real.sqrt_sq]; norm_num]
  exact Real.sqrt_le_sqrt (by nlinarith [sq_nonneg s])

-- calibration (kappa >= 1, b >= 0) can only lower d_cal: larger variance, smaller numerator
theorem calib_lowers (D b k s : ℝ) (hb : 0 ≤ b) (hk : 1 ≤ k) (hs : 0 ≤ s) :
    s ^ 2 + 0.05 ^ 2 ≤ (k * s) ^ 2 + 0.05 ^ 2 ∧ D - b ≤ D := by
  constructor
  · have : s ≤ k * s := by nlinarith
    nlinarith
  · linarith

-- C3's expectation for 15 independent unit normals at 3 sigma is below the 0.12 line
theorem familywise_expect : 1 - (0.9973 : ℝ) ^ 15 < 0.12 := by norm_num

-- frozen outcomes (k3b1_calib.out, k3b1_columns.out)
theorem c1_frozen_fails : (0.15 : ℝ) < 0.1561 := by norm_num            -- B1, G1, early-high ext mean pull
theorem c3_passes : (0.062 : ℝ) ≤ 0.12 := by norm_num                   -- largest P(max|z| > 3), gated generators
theorem c4_passes : (3.1068 : ℝ) ≤ 3.5061 := by norm_num                -- measured-WX max pull vs G1 p99
theorem ka_k5a_fails : (1e-4 : ℝ) < 1.09e-4 := by norm_num              -- KA-K5a deviation
theorem second_build_within : (4.2e-15 : ℝ) ≤ 1e-4 := by norm_num       -- route (ii-a) largest deviation

-- d_cal, early types: (R_data - R_A - b) > 0 and > 2 sqrt((kappa s)^2 + 0.05^2)  -> LAYOUT MISSES (data above)
-- rounding: R_data down, R_A, b, kappa, s up
theorem dcal_can_early_primary : (0 : ℝ) < 0.4866 - 0.1389 - 0.0041 ∧
    4 * ((1.0225 * 0.0501) ^ 2 + 0.05 ^ 2) < (0.4866 - 0.1389 - 0.0041 : ℝ) ^ 2 := by norm_num
theorem dcal_can_early_B1 : (0 : ℝ) < 0.5652 - 0.2811 - 0.0083 ∧
    4 * ((1.0338 * 0.0574) ^ 2 + 0.05 ^ 2) < (0.5652 - 0.2811 - 0.0083 : ℝ) ^ 2 := by norm_num
theorem dcal_alt_early_primary : (0 : ℝ) < 0.4867 - 0.1388 - 0.0037 ∧
    4 * ((1.0233 * 0.0501) ^ 2 + 0.05 ^ 2) < (0.4867 - 0.1388 - 0.0037 : ℝ) ^ 2 := by norm_num
theorem dcal_alt_early_B1 : (0 : ℝ) < 0.5652 - 0.2820 - 0.0075 ∧
    4 * ((1.0348 * 0.0574) ^ 2 + 0.05 ^ 2) < (0.5652 - 0.2820 - 0.0075 : ℝ) ^ 2 := by norm_num

-- d_cal, late types (reported): |R_data - R_A - b| <= 2 sqrt((kappa s)^2 + 0.05^2) -> LAYOUT CONSISTENT
-- rounding: R_data up, R_A down, kappa = 1, s down
theorem dcal_can_late_primary : (0.2769 - 0.1402 : ℝ) ^ 2 ≤ 4 * (0.1756 ^ 2 + 0.05 ^ 2) := by norm_num
theorem dcal_can_late_B1 : (0.5712 - 0.2732 : ℝ) ^ 2 ≤ 4 * (0.1721 ^ 2 + 0.05 ^ 2) := by norm_num
theorem dcal_alt_late_primary : (0.2769 - 0.1396 : ℝ) ^ 2 ≤ 4 * (0.1756 ^ 2 + 0.05 ^ 2) := by norm_num
theorem dcal_alt_late_B1 : (0.5712 - 0.2738 : ℝ) ^ 2 ≤ 4 * (0.1721 ^ 2 + 0.05 ^ 2) := by norm_num

-- POST HOC (AMENDMENTS A1): P2 fresh seeds bring early-high ext's mean pull within the line
theorem p2_within : (0.0080 : ℝ) ≤ 0.15 := by norm_num

-- POST HOC (AMENDMENTS A1): P3 shift of R_ext(early) from KO2's kernel interpolation error is far inside the miss margin
-- |dR| + 2 s_boot (0.0001 + 2 x 0.0002, rounded up to 0.0006) < m = (R_data - R_A) - 2 s_tot (primary 0.207, B1 0.133)
theorem p3_primary_inside : (0.0006 : ℝ) < 0.4866 - 0.1389 - 2 * 0.0708 := by norm_num
theorem p3_B1_inside : (0.0006 : ℝ) < 0.5652 - 0.2820 - 2 * 0.0760 := by norm_num
