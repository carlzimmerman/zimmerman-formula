/-
NEON07 wrong twins in Lean. Every theorem below states a deliberately broken version of a step in NEON07.lean and
MUST FAIL to compile (compile_MUTATE.txt records the errors).
  MT1: the sign of the psi'^2 term flipped: Kpp - U'' = -Khh psi'^2.
  MT2: the Cauchy-Schwarz bound with alpha^2 < 2K (the hypothesis alpha_B^2 < K dropped).
  MT3: zeta < 0 and the product of the roots of the quartic claimed positive.
kappa = 1/2 and 5.41 FITTED. Adopts nothing.
-/
import Mathlib

theorem MT1_vacuum_identity_flipped (Khh Khp Kpp Upp psi1 : ℝ) (h1 : Khh * psi1 + Khp = 0)
    (h2 : Upp = Khp * psi1 + Kpp) : Kpp - Upp = -(Khh * psi1 ^ 2) := by
  have e : Khp = -(Khh * psi1) := by linarith
  rw [h2, e]
  ring

theorem MT2_cauchy_schwarz_dropped (q a K : ℝ) (hK : 0 < K) (hq : q ^ 2 < K) (ha : a ^ 2 < 2 * K) :
    |q * a| < K := by
  have hsq : (q * a) ^ 2 < K ^ 2 := by
    rw [mul_pow]
    nlinarith [sq_nonneg q, sq_nonneg a]
  exact abs_lt_of_sq_lt_sq hsq hK.le

theorem MT3_negative_zeta (A K cd2 k2 zeta : ℝ) (hA : 0 < A) (hK : 0 < K) (hc : 0 < cd2) (hk : 0 < k2)
    (hz : zeta < 0) : 0 < A * K * cd2 * k2 / (A * zeta) := by
  positivity
