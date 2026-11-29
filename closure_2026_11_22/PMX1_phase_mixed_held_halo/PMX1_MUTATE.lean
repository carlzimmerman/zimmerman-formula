/-
PMX1 MUTATE twin (must FAIL) (2026-11-23). Lane closure_2026_11_22/PMX1_phase_mixed_held_halo.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only algebraic facts the lane uses; no number or word.
  L1 the held balance with dispersion support, s^2 = (1 - s) c with c = y - delta and s in [0, 1), has its root
     strictly increasing in c: more support delta lowers the held s (the coarse-grained layout falls below the law)
  L2 no held balance when the support exceeds the baryonic pull: delta > y leaves no s in [0, 1)
  L3 the net force on held charge: s/(1 - s) - (y + s) = (s^2 - (1 - s) y)/(1 - s) for s /= 1
-/
import Mathlib

namespace PMX1

theorem L1_monotone (s1 s2 c1 c2 : ℝ) (h1 : 0 ≤ s1) (h1' : s1 < 1) (h2 : 0 ≤ s2) (h2' : s2 < 1)
    (e1 : s1 ^ 2 = (1 - s1) * c1) (e2 : s2 ^ 2 = (1 - s2) * c2) (hc : c1 < c2) : s2 < s1 := by
  by_contra h
  push_neg at h
  have hc1 : 0 ≤ c1 := by
    by_contra hneg
    push_neg at hneg
    have hneg' : (1 - s1) * c1 < 0 := mul_neg_of_pos_of_neg (by linarith) hneg
    nlinarith [sq_nonneg s1]
  nlinarith [mul_nonneg (sub_nonneg.2 h) (add_nonneg h1 h2), mul_nonneg (sub_nonneg.2 h) hc1,
    mul_pos (show (0:ℝ) < 1 - s2 by linarith) (show (0:ℝ) < c2 - c1 by linarith)]

theorem L2_no_balance (s y d : ℝ) (hs : 0 ≤ s) (hs1 : s < 1) (h : y < d) : s ^ 2 ≠ (1 - s) * (y - d) := by
  intro e
  have hneg : (1 - s) * (y - d) < 0 := mul_neg_of_pos_of_neg (by linarith) (by linarith)
  nlinarith [sq_nonneg s]

theorem L3_net_force (s y : ℝ) (hs : s ≠ 1) : s / (1 - s) - (y + s) = (s ^ 2 - (1 - s) * y) / (1 - s) := by
  have h : (1 - s) ≠ 0 := sub_ne_zero.mpr (Ne.symm hs)
  field_simp
  ring

end PMX1
