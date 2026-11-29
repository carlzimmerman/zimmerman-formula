/-
IMF1 mutation twin (2026-11-20): each theorem is a false variant of the same-numbered theorem in IMF1.lean (one sign,
factor or inequality changed) with the certificate's proof kept, and each MUST FAIL to compile.
kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

theorem imf1_M1 (mmed s fs dG : ℝ) : (mmed + s) - (mmed + fs + dG) = s - fs + dG := by ring

theorem imf1_M2 (f f1 Y Y1 R : ℝ) (hf : 0 ≤ f) (hY : 0 ≤ Y) (hR : 0 < R) (h1 : f ≤ f1) (h2 : Y ≤ Y1) :
    f1 * Y1 / R ≤ f * Y / R := by
  apply div_le_div_of_nonneg_right _ hR.le
  have hf1 : 0 ≤ f1 := le_trans hf h1
  nlinarith [mul_le_mul h1 h2 hY hf1]

theorem imf1_M3 (f YB YL R q : ℝ) (hf : 0 ≤ f) (hR : 0 < R) (hYB : 0 ≤ YB) (hBL : YB ≤ YL)
    (hL : f * YB / R ≤ q) : f * YL / R ≤ q := by
  have : f * YB / R ≤ f * YL / R := by
    apply div_le_div_of_nonneg_right _ hR.le
    exact mul_le_mul_of_nonneg_left hBL hf
  linarith

theorem imf1_M4 (fs c fc : ℝ) (hfs : 0 ≤ fs) (hc : c ≤ 1) : fs + fc ≤ fs * c + fc := by
  nlinarith

theorem imf1_M5 (c : ℝ) (hc0 : 0 ≤ c) (hc : c ≤ 21 / 25) : (57 / 1000 : ℝ) * c + 11 / 1000 ≤ 55 / 1000 := by
  nlinarith

theorem imf1_M6 : (69 / 1000 : ℝ) * (742 / 10) / (541 / 100) ≤ 9085 / 10000 := by
  norm_num

theorem imf1_M7 (c0 : ℝ) (hc : 141 / 100 ≤ c0) :
    9085 / 10000 < ((45 / 1000 : ℝ) * c0 + 11 / 1000) * (642 / 10) / (541 / 100) := by
  rw [lt_div_iff₀ (by norm_num : (0 : ℝ) < 541 / 100)]
  nlinarith
