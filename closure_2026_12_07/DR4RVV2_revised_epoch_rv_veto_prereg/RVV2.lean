/- DR4RVV2 certificate: the word arithmetic from counts.out / score.out (printed numbers, exact fractions for the
   counts). Information only. kappa = 1/2 FITTED. Adopts nothing. -/
import Mathlib

-- C2: 215 of 2,518 clean stars FAIL, under the line 0.25
theorem c2_passes : (215 : ℚ) / 2518 ≤ 1 / 4 := by norm_num

-- C3: 17 of 104 against 898 of 7,788; z < 2, i.e. (r1 - r2)^2 < 4 se^2 with r1 > r2. So C3 FAILS and the word is NO WORD.
theorem c3_order : (898 : ℚ) / 7788 < 17 / 104 := by norm_num
theorem c3_fails :
    ((17 : ℚ) / 104 - 898 / 7788) ^ 2
      < 4 * ((17 / 104) * (1 - 17 / 104) / 104 + (898 / 7788) * (1 - 898 / 7788) / 7788) := by norm_num

-- Power: S = (mu_B - mu_N) / sd_N. Under 2 on Q2 (both footings) and on Q1 canonical; at least 2 on Q1 alt.
theorem s_q2_can : (1.1482 : ℚ) - 1.0438 < 2 * 0.1026 := by norm_num
theorem s_q2_alt : (1.1755 : ℚ) - 1.0423 < 2 * 0.0998 := by norm_num
theorem s_q1_can : (1.1509 : ℚ) - 1.0346 < 2 * 0.0621 := by norm_num
theorem s_q1_alt : (2 : ℚ) * 0.0569 ≤ 1.1619 - 1.0391 := by norm_num

-- The numeric lines on Q1 alt (D1's reading, POST COUNTS): (g - mu_N) / sd_N >= 2 and (mu_B - g) / sd_B < 2.
theorem q1_alt_lines : (2 : ℚ) * 0.0569 ≤ 1.1675 - 1.0391 ∧ (1.1619 : ℚ) - 1.1675 < 2 * 0.0598 := by
  constructor <;> norm_num

-- Q2 (information): g within one sd_N of the companion sky and under 2 sd_B below the boost sky, both footings.
theorem q2_info :
    |(1.0475 : ℚ) - 1.0438| < 0.1026 ∧ (1.1482 : ℚ) - 1.0475 < 2 * 0.1065 ∧
    |(1.0200 : ℚ) - 1.0423| < 0.0998 ∧ (1.1755 : ℚ) - 1.0200 < 2 * 0.0911 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [abs_lt]; constructor <;> norm_num
  · norm_num
  · rw [abs_lt]; constructor <;> norm_num
  · norm_num

-- Q2 against NE with the combined error: |d| < 2 sqrt(s1^2 + s2^2), as squares, both footings.
theorem q2_vs_ne :
    ((1.0475 : ℚ) - 1.1975) ^ 2 < 4 * (0.100 ^ 2 + 0.0562 ^ 2) ∧
    ((1.0200 : ℚ) - 1.185) ^ 2 < 4 * (0.095 ^ 2 + 0.0562 ^ 2) := by
  constructor <;> norm_num
