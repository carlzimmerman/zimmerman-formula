/-
MSE1 MUTATE twin (must FAIL to compile). False versions of M2 and M3:
  X2 inflow-only conversion CAN balance the tension (claimed equality).
  X3 the outward converting flux is bounded ABOVE by T/vmax.
kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

namespace MSE1_MUTATE

theorem X2_inflow_balances (Phi2 v2 V T : ℝ) (hP : 0 ≤ Phi2) (hv : v2 ≤ 0) (hV : 0 ≤ V)
    (hT : 0 < T) : Phi2 * (v2 - V) = T := by
  nlinarith [mul_nonpos_of_nonneg_of_nonpos hP (show v2 - V ≤ 0 by linarith)]

theorem X3_flux_upper (Phi1 Phi2 v1 v2 V T vmax : ℝ) (h1 : 0 ≤ Phi1) (h2 : 0 ≤ Phi2) (hv1 : v1 ≤ vmax)
    (hv2 : v2 ≤ 0) (hV : 0 ≤ V) (hbal : Phi1 * (v1 - V) + Phi2 * (v2 - V) = T) : Phi1 * vmax ≤ T := by
  nlinarith

end MSE1_MUTATE
