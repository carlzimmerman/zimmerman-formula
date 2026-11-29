/-
IMF1 algebra certificate (2026-11-20). Certifies the algebra the IMF1 pin note uses, not physics, not any number's
source, not any label. kappa = 1/2 FITTED; not theory closed.
  T1  log-scale bookkeeping: anchor (m_med + s) minus the GAMA-like total scale (m_med + fs + dG) is s - fs - dG
  T2  the census quantity is monotone: f <= f1, Y <= Y1 (all positive) give f Y / R <= f1 Y1 / R
  T3  a smaller amount is allowed whenever a larger one is: Y_B <= Y_L and f Y_L / R <= q give f Y_B / R <= q
  T4  a non-positive offset (factor c <= 1) cannot raise the galaxy fraction: f_star c + f_cold <= f_star + f_cold
  T5  the pinned upper galaxy fraction: c <= 21/25 (10^-0.076 < 0.84) gives (57/1000) c + 11/1000 <= 59/1000
  T6  LCDM allowed at the pinned upper fraction: (59/1000)(742/10) / (541/100) <= 9085/10000
  T7  the double count: a factor c0 >= 141/100 (10^0.15 > 1.41) on 45/1000 puts LCDM's Q above the line
-/
import Mathlib

theorem imf1_T1 (mmed s fs dG : ℝ) : (mmed + s) - (mmed + fs + dG) = s - fs - dG := by ring

theorem imf1_T2 (f f1 Y Y1 R : ℝ) (hf : 0 ≤ f) (hY : 0 ≤ Y) (hR : 0 < R) (h1 : f ≤ f1) (h2 : Y ≤ Y1) :
    f * Y / R ≤ f1 * Y1 / R := by
  apply div_le_div_of_nonneg_right _ hR.le
  have hf1 : 0 ≤ f1 := le_trans hf h1
  nlinarith [mul_le_mul h1 h2 hY hf1]

theorem imf1_T3 (f YB YL R q : ℝ) (hf : 0 ≤ f) (hR : 0 < R) (_hYB : 0 ≤ YB) (hBL : YB ≤ YL)
    (hL : f * YL / R ≤ q) : f * YB / R ≤ q := by
  have : f * YB / R ≤ f * YL / R := by
    apply div_le_div_of_nonneg_right _ hR.le
    exact mul_le_mul_of_nonneg_left hBL hf
  linarith

theorem imf1_T4 (fs c fc : ℝ) (hfs : 0 ≤ fs) (hc : c ≤ 1) : fs * c + fc ≤ fs + fc := by
  nlinarith

theorem imf1_T5 (c : ℝ) (_hc0 : 0 ≤ c) (hc : c ≤ 21 / 25) : (57 / 1000 : ℝ) * c + 11 / 1000 ≤ 59 / 1000 := by
  nlinarith

theorem imf1_T6 : (59 / 1000 : ℝ) * (742 / 10) / (541 / 100) ≤ 9085 / 10000 := by
  norm_num

theorem imf1_T7 (c0 : ℝ) (hc : 141 / 100 ≤ c0) :
    9085 / 10000 < ((45 / 1000 : ℝ) * c0 + 11 / 1000) * (742 / 10) / (541 / 100) := by
  rw [lt_div_iff₀ (by norm_num : (0 : ℝ) < 541 / 100)]
  nlinarith
