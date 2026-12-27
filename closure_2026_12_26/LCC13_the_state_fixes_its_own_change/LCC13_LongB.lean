import LCC13_Statement
/-! G3 (b): galaxies, clusters and the mean universe are within reach; and how near the first condition comes to failing at the far corner. -/
namespace LCC13

theorem g3b (G H rho nu a0D0 d C lo hi : ℝ) (hG : 0 < G) (hH : 0 < H) (h1 : 3 * H ^ 2 / (80 * Real.pi * G) ≤ rho) (h2 : rho ≤ 3 * H ^ 2 / (8 * Real.pi * G)) (h3 : 0 ≤ nu) (h4 : nu ≤ rho)
    (h5 : 0 ≤ a0D0) (h6 : a0D0 ≤ 2 * H) (h7 : 0 ≤ d) (h8 : d ≤ 1 / 1000) (h9 : 0 ≤ C) (h10 : C * d * H ≤ 1 / 2) (h11 : 998 / 1000 ≤ lo) (h12 : hi ≤ 1002 / 1000) :
    9 * Real.pi * G * nu ^ 2 * hi * (C * d) ^ 2 < lo ^ 3 * rho ∧ 17 * nu * d + 16 * (a0D0 * d) ^ 2 / (Real.pi * G * lo) < 3 * lo * rho ∧ 2 * hi ≤ 3 * lo ∧ 8 * d ≤ lo := by
  have p := Real.pi_pos
  have r0 : 0 < rho := lt_of_lt_of_le (by positivity) h1
  have pg : 0 < Real.pi * G := by positivity
  have e2 : 8 * (Real.pi * G) * rho ≤ 3 * H ^ 2 := by rw [le_div_iff₀ (by positivity)] at h2; linarith
  have e1 : 3 * H ^ 2 ≤ 80 * (Real.pi * G) * rho := by rw [div_le_iff₀ (by positivity)] at h1; linarith
  have l0 : 0 < lo := by linarith
  have cd : (C * d) ^ 2 * H ^ 2 ≤ 1 / 4 := by
    have : (C * d * H) ^ 2 ≤ (1 / 2) ^ 2 := pow_le_pow_left₀ (by positivity) h10 2
    nlinarith
  have l3 : (998 / 1000 : ℝ) ^ 3 ≤ lo ^ 3 := pow_le_pow_left₀ (by norm_num) h11 3
  refine ⟨?_, ?_, by linarith, by linarith⟩
  · have a : 9 * Real.pi * G * nu ^ 2 * hi * (C * d) ^ 2 ≤ 9 * (Real.pi * G) * rho ^ 2 * (1002 / 1000) * (C * d) ^ 2 := by
      have n2 : nu ^ 2 ≤ rho ^ 2 := pow_le_pow_left₀ h3 h4 2
      have : nu ^ 2 * hi ≤ rho ^ 2 * (1002 / 1000) := by nlinarith [sq_nonneg nu]
      have q : 0 ≤ 9 * (Real.pi * G) * (C * d) ^ 2 := by positivity
      nlinarith [mul_le_mul_of_nonneg_left this q]
    have b : 9 * (Real.pi * G) * rho ^ 2 * (1002 / 1000) * (C * d) ^ 2 ≤ 27 / 32 * (1002 / 1000) * rho := by
      have s : 8 * (Real.pi * G) * rho * (C * d) ^ 2 ≤ 3 / 4 := by nlinarith [mul_le_mul_of_nonneg_right e2 (sq_nonneg (C * d))]
      nlinarith [mul_le_mul_of_nonneg_left s r0.le]
    have c : 27 / 32 * (1002 / 1000) * rho < (998 / 1000 : ℝ) ^ 3 * rho := mul_lt_mul_of_pos_right (by norm_num) r0
    exact lt_of_le_of_lt (a.trans b) (c.trans_le (mul_le_mul_of_nonneg_right l3 r0.le))
  · have a : 17 * nu * d ≤ 17 / 1000 * rho := by nlinarith [mul_le_mul h4 h8 h7 r0.le]
    have b : 16 * (a0D0 * d) ^ 2 / (Real.pi * G * lo) ≤ 2 / 1000 * rho := by
      rw [div_le_iff₀ (by positivity)]
      have s : (a0D0 * d) ^ 2 ≤ (2 * H * (1 / 1000)) ^ 2 := pow_le_pow_left₀ (by positivity) (mul_le_mul h6 h8 h7 (by positivity)) 2
      have t : (Real.pi * G) * rho * (998 / 1000) ≤ rho * (Real.pi * G * lo) := by nlinarith [mul_pos pg r0]
      nlinarith
    nlinarith

/-- at the far corner the first condition holds with less than a sixth to spare -/
example : 9 * Real.pi * 1 * (3 / (8 * Real.pi)) ^ 2 * (1002 / 1000) * (500 * (1 / 1000)) ^ 2 > 85 / 100 * ((998 / 1000) ^ 3 * (3 / (8 * Real.pi))) := by
  have p := Real.pi_pos
  have : 9 * Real.pi * 1 * (3 / (8 * Real.pi)) ^ 2 * (1002 / 1000) * (500 * (1 / 1000)) ^ 2 = (9 * 3 / 8 * (1002 / 1000) * (1 / 4)) * (3 / (8 * Real.pi)) := by field_simp; norm_num
  rw [this, ← mul_assoc]; exact mul_lt_mul_of_pos_right (by norm_num) (by positivity)

end LCC13
