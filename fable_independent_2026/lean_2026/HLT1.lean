import Mathlib

/-!
# HLT1 — health of form B's clock + law sector on a galaxy background (closure_2026_12_10/HLT1_galaxy_background_health)

The algebra behind the lane's words, over Mathlib's reals. The quadratic actions, Euler-Lagrange symbols and
determinants are sympy (`hlt1_derive.py`); their closed forms enter here as hypotheses or definitions.

* `sky1_root_sign`: a determinant -(omega^2 D0) - C = 0 with D0 > 0 has omega^2 < 0 when C > 0 (SKY1's frozen
  Hessian symbol, C = 3 K P0 g (...)) and omega^2 = 0 when C = 0 (the Euler-Lagrange symbol: the khronon's gradient
  density is rho_tau = 0 at SKY1's point). The pair is an artefact of the frozen symbol.
* `kappa_ge_one`: kappa = 1 + gamma_L F' >= 1, so kappa D.P has the sign of D.P (B0').
* `chi_pos`: the khronon's kinetic coefficient chi = q/(1 + G q) + mu^2/K is > 0: no ghost.
* `c2_nonneg`: the gradient coefficient rho_tau G K/(K + G mu^2) is >= 0 when rho_tau >= 0: no gradient instability.
* `soft_side_forced`: with the cold component rho_d >= 0 and kappa > 0, rho_tau = kappa Pi + rho_d < 0 forces Pi < 0.
* `stiffness_off`: the one-sided stiffness G(Pi) vanishes at Pi <= 0.
* `soft_rate_bounded`: on the soft side (G = 0) and rho_tau < 0 the growth rate obeys
  -Omega^2 <= |rho_tau| (h - K) at every k: bounded, not k-proportional.
* `excess_across`, `excess_along`: h - K = K x across (h = K(1+x)), K x (x + 2) along (h = K(1+x)^2).
* `spherical_phantom_pos`: m (1 + s) - 2 s > 0 for m in [0, 3], s in [-1, -1/2]: D.P > 0 for every spherical profile.
* `lobe_across_neg`: the host-field lobe depth -(x+1)^(3/2)/(x (x+2)^(3/2)) is < 0 for x > 0.
-/

namespace HLT1

theorem sky1_root_sign (D0 C W : ℝ) (hD : 0 < D0) (hdet : -(W * D0) - C = 0) :
    (0 < C → W < 0) ∧ (C = 0 → W = 0) := by
  have h : W * D0 = -C := by linarith
  constructor
  · intro hC
    by_contra hW
    push_neg at hW
    nlinarith [mul_nonneg hW hD.le]
  · intro hC
    rw [hC, neg_zero] at h
    rcases mul_eq_zero.mp h with h1 | h1
    · exact h1
    · exact absurd h1 (ne_of_gt hD)

theorem kappa_ge_one (gam F1 : ℝ) (hg : 0 ≤ gam) (hF : 0 ≤ F1) : 1 ≤ 1 + gam * F1 := by
  nlinarith [mul_nonneg hg hF]

theorem chi_pos (q G m K : ℝ) (hq : 0 < q) (hG : 0 ≤ G) (hm : 0 ≤ m) (hK : 0 < K) :
    0 < q / (1 + G * q) + m / K := by
  have h1 : 0 < q / (1 + G * q) := div_pos hq (by nlinarith [mul_nonneg hG hq.le])
  have h2 : 0 ≤ m / K := div_nonneg hm hK.le
  linarith

theorem c2_nonneg (rho G K m : ℝ) (hr : 0 ≤ rho) (hG : 0 ≤ G) (hK : 0 < K) (hm : 0 ≤ m) :
    0 ≤ rho * G * K / (K + G * m) := by
  apply div_nonneg (mul_nonneg (mul_nonneg hr hG) hK.le)
  nlinarith [mul_nonneg hG hm]

theorem soft_side_forced (kap Pi rhod rho : ℝ) (hk : 0 < kap) (hd : 0 ≤ rhod)
    (hrho : rho = kap * Pi + rhod) (hneg : rho < 0) : Pi < 0 := by
  by_contra h
  push_neg at h
  nlinarith [mul_nonneg hk.le h]

/-- The one-sided stiffness: on where Pi > 0, off otherwise. -/
noncomputable def Gstiff (g Pi : ℝ) : ℝ := if 0 < Pi then g else 0

theorem stiffness_off (g Pi : ℝ) (h : Pi ≤ 0) : Gstiff g Pi = 0 := by
  unfold Gstiff
  rw [if_neg (not_lt.mpr h)]

theorem soft_rate_bounded (rho K h k2 m : ℝ) (hK : 0 < K) (hKh : K ≤ h) (hk : 0 < k2) (hm : 0 ≤ m)
    (hr : rho < 0) : -rho * (k2 / (k2 / h + m) - K) ≤ -rho * (h - K) := by
  have hh : 0 < h := lt_of_lt_of_le hK hKh
  have hq : 0 < k2 / h := div_pos hk hh
  have hpos : 0 < k2 / h + m := by linarith
  have hb : k2 / (k2 / h + m) ≤ h := by
    rw [div_le_iff₀ hpos]
    have : h * (k2 / h + m) = k2 + h * m := by field_simp
    nlinarith [mul_nonneg hh.le hm]
  have hnr : 0 ≤ -rho := by linarith
  exact mul_le_mul_of_nonneg_left (by linarith) hnr

theorem excess_across (K x : ℝ) : K * (1 + x) - K = K * x := by ring

theorem excess_along (K x : ℝ) : K * (1 + x) ^ 2 - K = K * x * (x + 2) := by ring

theorem spherical_phantom_pos (m s : ℝ) (hm0 : 0 ≤ m) (hm3 : m ≤ 3) (hs1 : -1 ≤ s) (hs2 : s ≤ -1 / 2) :
    0 < m * (1 + s) - 2 * s := by
  nlinarith [mul_nonneg hm0 (by linarith : (0 : ℝ) ≤ 1 + s)]

theorem lobe_across_neg (x : ℝ) (hx : 0 < x) :
    -((x + 1) * Real.sqrt (x + 1)) / (x * ((x + 2) * Real.sqrt (x + 2))) < 0 := by
  have h1 : 0 < (x + 1) * Real.sqrt (x + 1) := mul_pos (by linarith) (Real.sqrt_pos.mpr (by linarith))
  have h2 : 0 < x * ((x + 2) * Real.sqrt (x + 2)) :=
    mul_pos hx (mul_pos (by linarith) (Real.sqrt_pos.mpr (by linarith)))
  exact div_neg_of_neg_of_pos (by linarith) h2

end HLT1

#print axioms HLT1.sky1_root_sign
#print axioms HLT1.kappa_ge_one
#print axioms HLT1.chi_pos
#print axioms HLT1.c2_nonneg
#print axioms HLT1.soft_side_forced
#print axioms HLT1.stiffness_off
#print axioms HLT1.soft_rate_bounded
#print axioms HLT1.excess_across
#print axioms HLT1.excess_along
#print axioms HLT1.spherical_phantom_pos
#print axioms HLT1.lobe_across_neg
