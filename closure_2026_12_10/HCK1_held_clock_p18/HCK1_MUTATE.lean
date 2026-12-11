/-
HCK1 MUTATE twin: every theorem below is a planted false claim; this file must FAIL to compile (exit 1), with one
error per mutant. M1: the L2 bound with the sign of x^2 flipped; M2: Mars exclusion claimed at mu_K = 1e5 per Mpc,
below the ceiling 1.417e5; M3: D1's obstruction without the m_K2 factor (held clock claimed inconsistent at m_K2 = 0).
-/
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

namespace HCK1M

theorem M1_excess_sign (x : ℝ) (h0 : 0 < x) (h1 : x ≤ 1 / 10) :
    Real.cos x + x * Real.sin x - 1 ≤ -(9 / 20) * x ^ 2 := by
  have hx : |x| ≤ 1 := by rw [abs_of_pos h0]; linarith
  have hc := Real.cos_bound hx
  have hs := Real.sin_bound hx
  rw [abs_of_pos h0] at hc hs
  have hc' := (abs_le.mp hc).2
  have hs' := (abs_le.mp hs).2
  have hxs : x * Real.sin x ≤ x * (x - x ^ 3 / 6 + x ^ 5 / 100) :=
    mul_le_mul_of_nonneg_left (by linarith) h0.le
  nlinarith [sq_nonneg x, pow_pos h0 4, pow_pos h0 6]

noncomputable def GM : ℝ := 132712440018 * 10 ^ 9
noncomputable def Mpc : ℝ := 30857 * 10 ^ 18

theorem M2_exclusion_below_ceiling :
    (14 : ℝ) / 10 ^ 16 < (9 / 20) * GM * (100000 / Mpc) ^ 2 := by
  unfold GM Mpc; norm_num

theorem M3_no_mK2 (k m v A : ℝ) (hk : k ≠ 0) (hA : A ≠ 0) (h : 2 * k * m * v * A = 0) : v = 0 := by
  rcases mul_eq_zero.mp h with h2 | h2
  · rcases mul_eq_zero.mp h2 with h3 | h3
    · rcases mul_eq_zero.mp h3 with h4 | h4
      · norm_num at h4
      · exact absurd h4 hk
    · simp_all
  · exact absurd h2 hA

end HCK1M
