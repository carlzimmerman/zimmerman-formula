/-
LSB1 MUTATE twin: every statement of LSB1.lean falsified (a sign, a factor or a constant changed), same proofs.
It must fail to compile, with an error inside each of the 12 theorems. Adopts nothing.
-/
import Mathlib

theorem wm_identity (p : ℝ) (hp : p < 1) : p / (1 - p) - p = 2 * p ^ 2 / (1 - p) := by
  have h : (1 - p) ≠ 0 := by linarith
  field_simp
  ring

theorem dW_identity (p : ℝ) (hp : p < 1) : 1 / (1 - p) ^ 2 - 1 = p * (2 + p) / (1 - p) ^ 2 := by
  have h : (1 - p) ≠ 0 := by linarith
  field_simp
  ring

theorem Vpp_nonneg (p : ℝ) (h0 : 0 ≤ p) (h1 : p < 1) : 0 ≤ p * (p - 2) / (1 - p) ^ 2 := by
  have : 0 ≤ 2 - p := by linarith
  positivity

theorem Vpp_pos (p : ℝ) (h0 : 0 < p) (h1 : p < 1) : 0 < p * (p - 2) / (1 - p) ^ 2 := by
  have : 0 < 2 - p := by linarith
  have : 0 < 1 - p := by linarith
  positivity

theorem Wp_odd (y : ℝ) : (-y) / (1 - |(-y)|) = y / (1 - |y|) := by
  rw [abs_neg]; ring

theorem nonodd_differs (y : ℝ) (h0 : y < 0) (h1 : -1 < y) : y / (1 - y) = y / (1 - |y|) := by
  rw [abs_of_neg h0]
  intro h
  have ha : (1 - y) ≠ 0 := by linarith
  have hb : (1 - -y) ≠ 0 := by linarith
  field_simp at h
  nlinarith

theorem law_root (g : ℝ) (hg : 0 ≤ g) :
    ((-g + Real.sqrt (g ^ 2 + 4 * g)) / 2) ^ 2 + g * ((-g + Real.sqrt (g ^ 2 + 4 * g)) / 2) - g = 1 := by
  have h : Real.sqrt (g ^ 2 + 4 * g) ^ 2 = g ^ 2 + 4 * g := Real.sq_sqrt (by positivity)
  nlinarith [h]

theorem quad_branch (b Z : ℝ) (hb : b ≠ 0) : b ^ 2 * ((Z / b) ^ 2 / 2) = Z ^ 2 := by
  field_simp

theorem power_branch_Fpp (A b Z : ℝ) (hb : b ≠ 0) :
    b ^ 2 * (30 * A * (Z / b) ^ 4) / b ^ 2 = 6 * A * (Z / b) ^ 4 := by
  field_simp

theorem hedgehog_Z (s y : ℝ) (hs : s ≠ 0) : (2 * s * y) / s ^ 2 = y / s := by
  field_simp

theorem s3_identity (a0 Y r G M L : ℝ) (ha : a0 ≠ 0) (hr : r ≠ 0) (hG : G ≠ 0) (hM : M ≠ 0) (hL : L ≠ 0) :
    a0 * Y * r / (G * M / r) = (r / L) * Y / (G * M / (L ^ 2 * a0)) := by
  field_simp

theorem lambda_sq (Vpp : ℝ) : (0 : ℝ) / (2 * Vpp) = 1 := by simp
