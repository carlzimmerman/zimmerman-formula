/- HCK1 A3 MUTATE twin: every theorem here is false and must fail to compile (exit 1). -/
import Mathlib

namespace HCK1A3M

def SelfConsistent (U : Set ℝ) (psiIn psiOut : ℝ → ℝ) (R : ℝ) : Prop :=
  (∀ r, 0 < r → r < R → psiIn r ∈ U) ∧ (∀ r, R < r → psiOut r ∉ U)

/-- M1: uniqueness claimed in W_P (false: with U = {0} and an exterior never 0, R = 2 is also consistent). -/
theorem M1_unique : ¬ SelfConsistent {0} (fun _ => 0) (fun r => r) 2 := by
  intro h; simp [SelfConsistent] at h

/-- M2: the deep-MOND reader -p(1-p)/p' claimed equal to r on the law (false at x = 1, r = 1: it is 3/2). -/
theorem M2_wrong_reader :
    -((1:ℝ) / (1 + 1)) * (1 - 1 / (1 + 1)) / ((-2 * 1 * (1 + 1) / ((2 + 1) * 1)) / (1 + 1) ^ 2) = 1 := by
  norm_num

/-- M3: c_s^2 = 1 - 1/Q positive at Q = 1/2 (false: it is -1). -/
theorem M3_cs2_positive : (0:ℝ) < 1 - 1 / (1 / 2) := by
  norm_num

/-- M4: the constant-branch embedded bound at Mars passes (false: L_K = 1.16 J/m^3 gives ~2.5e-14). -/
theorem M4_constant_bound :
    10 * 4 * Real.pi * 6.674e-11 * 1.16 * 2.28e11 / (2.998e8) ^ 2 < 1.4e-15 := by
  have := Real.pi_gt_three
  rw [div_lt_iff₀ (by norm_num)]
  nlinarith

end HCK1A3M
