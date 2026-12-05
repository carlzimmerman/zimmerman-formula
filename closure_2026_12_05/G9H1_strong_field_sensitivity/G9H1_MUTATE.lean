/-
G9H1 MUTATE: each declaration plants an error and must FAIL to compile.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

def ah1_lo : ℚ := -4 / 10 ^ 6 - 31 / 10 ^ 6
def ah1_hi : ℚ := -4 / 10 ^ 6 + 37 / 10 ^ 6
def ah2_bd : ℚ := 16 / 10 ^ 10

/-- TM1: KA2 with the alp/lam coefficient's sign flipped (alpha2 = (alp/2)(alp/lam + 1)): false in general. -/
theorem TM1 (alp lam Om : ℚ) (hl : lam ≠ 0) :
    -(alp * (alp + 11 * lam) / (3 * lam)) * Om = (-4 * alp - 2 / 3 * ((alp / 2) * (alp / lam + 1))) * Om := by
  field_simp
  ring

/-- TM2: a planted alpha-hat1 = -4e-5 (khronometric-sized, alp = 1e-5) inside the pulsar interval: false. -/
theorem TM2 : ah1_lo < (-4 : ℚ) / 10 ^ 5 := by unfold ah1_lo; norm_num

/-- TM3: a planted alpha-hat2 = 2e-9 below the bound: false. -/
theorem TM3 : |(2 : ℚ) / 10 ^ 9| < ah2_bd := by unfold ah2_bd; norm_num

/-- TM4: the margin misread as 3.7e-5 (upper width instead of the nearer edge): false. -/
theorem TM4 : min ((0 : ℚ) - ah1_lo) (ah1_hi - 0) = 37 / 10 ^ 6 := by unfold ah1_lo ah1_hi; norm_num

/-- TM5: the branch-H size comparison with (mu_K a_b)^2 = 3e-9 at the binary separation in place of (mu_K R)^2:
3e-9 below 1.6e-9: false. -/
theorem TM5 : (3 : ℚ) / 10 ^ 9 < ah2_bd := by unfold ah2_bd; norm_num
