/-
DSW1 MUTATE twin (must FAIL): claims the critical bubble is stable (E'' > 0) when w' < 0;
DSW1 certificate (2026-11-22). Lane closure_2026_11_22/DSW1_dynamical_switch.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only the algebra and logic the lane's theorems use; no number.
  B1 critical bubble (NG-E ii): with E'(R) = 4 pi R^2 (w - dV) + 8 pi R S = 0, E''(R) = 8 pi R (w - dV) + 4 pi R^2 w' + 8 pi S
     equals 4 pi R^2 w' - 8 pi S, and is negative when w' < 0 and S >= 0
  B2 the held energy density rises with s: w'(s) = s/(1 - s) > 0 on 0 < s < 1
  P1 parity / memory (NG-P): if two instants have the same local state and different counts, no function of the state is the count
     (hence none is Theta(n - k) when the two counts lie on either side of k)
  L1 latent mismatch (NG-L): any single lambda misses one of two marginal costs a, b by at least |a - b| / 2
-/
import Mathlib

namespace DSW1M

theorem B1_bubble_stable_MUTATE (R S w dw dV : ℝ) (hR : 0 < R) (hS : 0 ≤ S)
    (heq : 4 * Real.pi * R ^ 2 * (w - dV) + 8 * Real.pi * R * S = 0) (hw : dw < 0) :
    0 < 8 * Real.pi * R * (w - dV) + 4 * Real.pi * R ^ 2 * dw + 8 * Real.pi * S := by
  have hpi : 0 < Real.pi := Real.pi_pos
  have h1 : 0 < R ^ 2 := by positivity
  nlinarith [mul_pos (mul_pos hpi h1) (neg_pos.mpr hw), mul_nonneg hpi.le hS, heq]

end DSW1M
