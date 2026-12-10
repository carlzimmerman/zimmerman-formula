import Mathlib

/-!
# HLT1 MUTATE twin: each statement below is a planted error and must FAIL to compile (lake env lean exits 1).
* `mut_kinetic_flip`: kinetic sign flipped (mu^2 -> -mu^2): chi = q/(1 + G q) - m/K > 0 claimed (false at small q).
* `mut_dropped_constraint`: rho_d >= 0 dropped: rho_tau < 0 claimed to force Pi < 0 (false: rho_d < 0 can do it).
* `mut_two_sided`: two-sided stiffness (G > 0 on the soft side): the bounded-rate claim (false: grows like k^2).
* `mut_negative_rho`: gradient coefficient claimed >= 0 with rho_tau < 0 (false).
-/

namespace HLT1M

theorem mut_kinetic_flip (q G m K : ℝ) (hq : 0 < q) (hG : 0 ≤ G) (hm : 0 ≤ m) (hK : 0 < K) :
    0 < q / (1 + G * q) - m / K := by
  have h1 : 0 < q / (1 + G * q) := div_pos hq (by nlinarith [mul_nonneg hG hq.le])
  have h2 : 0 ≤ m / K := div_nonneg hm hK.le
  linarith

theorem mut_dropped_constraint (kap Pi rhod rho : ℝ) (hk : 0 < kap)
    (hrho : rho = kap * Pi + rhod) (hneg : rho < 0) : Pi < 0 := by
  by_contra h
  push_neg at h
  nlinarith [mul_nonneg hk.le h]

theorem mut_two_sided (rho K h k2 m G : ℝ) (hK : 0 < K) (hKh : K ≤ h) (hk : 0 < k2) (hm : 0 ≤ m)
    (hG : 0 < G) (hr : rho < 0) :
    -rho * (k2 / ((k2 / h) / (1 + G * (k2 / h)) + m) - K) ≤ -rho * (h - K) := by
  have hh : 0 < h := lt_of_lt_of_le hK hKh
  have hq : 0 < k2 / h := div_pos hk hh
  have hpos : 0 < (k2 / h) / (1 + G * (k2 / h)) + m := by
    have : 0 < (k2 / h) / (1 + G * (k2 / h)) := div_pos hq (by nlinarith [mul_pos hG hq])
    linarith
  have hb : k2 / ((k2 / h) / (1 + G * (k2 / h)) + m) ≤ h := by
    rw [div_le_iff₀ hpos]
    nlinarith [mul_nonneg hh.le hm]
  have hnr : 0 ≤ -rho := by linarith
  exact mul_le_mul_of_nonneg_left (by linarith) hnr

theorem mut_negative_rho (rho G K m : ℝ) (hr : rho < 0) (hG : 0 < G) (hK : 0 < K) (hm : 0 ≤ m) :
    0 ≤ rho * G * K / (K + G * m) := by
  apply div_nonneg (mul_nonneg (mul_nonneg hr.le hG.le) hK.le)
  nlinarith [mul_nonneg hG.le hm]

end HLT1M
