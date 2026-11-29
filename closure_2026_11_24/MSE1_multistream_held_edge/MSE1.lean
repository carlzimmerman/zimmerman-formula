/-
MSE1 algebra certificate (2026-11-24). Lane closure_2026_11_24/MSE1_multistream_held_edge.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies only algebraic steps the lane uses; no number or word.
Edge layer per unit area: converting streams join it at mass rates Phi1 (outward, speed v1) and Phi2 (inward, v2 <= 0);
layer velocity V; edge tension T > 0 inward. m dV/dt = Phi1 (v1 - V) + Phi2 (v2 - V) - T.
  M1 balance identity: m dV/dt computed from d(mV)/dt - V dm/dt equals the stationary form; stationary iff
     Phi1 (v1 - V) + Phi2 (v2 - V) = T.
  M2 inflow only (Phi1 = 0, v2 <= 0 <= V, Phi2 >= 0, T > 0): no stationary balance.
  M3 required flux: with v1 <= vmax, vmax > 0, V >= 0, v2 <= 0, Phi's >= 0, a balance forces Phi1 * vmax >= T.
  M4 one stream: Phi (v - V) = T > 0, Phi > 0 gives dissipation (1/2) Phi (v - V)^2 = T^2/(2 Phi) > 0.
  M5 mass budget: Phi1 * vmax >= T and T > Phi_law * vmax imply Phi1 > Phi_law.
  M6 converted momentum deleted (reading O as written): delivered momentum 0, so 0 - T < 0: no balance.
-/
import Mathlib

namespace MSE1

theorem M1_balance_identity (Phi1 Phi2 v1 v2 V T : ℝ) :
    (Phi1 * v1 + Phi2 * v2 - T) - V * (Phi1 + Phi2) = Phi1 * (v1 - V) + Phi2 * (v2 - V) - T := by
  ring

theorem M2_inflow_only_cannot_balance (Phi2 v2 V T : ℝ) (hP : 0 ≤ Phi2) (hv : v2 ≤ 0) (hV : 0 ≤ V)
    (hT : 0 < T) : Phi2 * (v2 - V) ≠ T := by
  have h1 : v2 - V ≤ 0 := by linarith
  have h2 : Phi2 * (v2 - V) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos hP h1
  intro h; linarith

theorem M3_required_flux (Phi1 Phi2 v1 v2 V T vmax : ℝ) (h1 : 0 ≤ Phi1) (h2 : 0 ≤ Phi2) (hv1 : v1 ≤ vmax)
    (hv2 : v2 ≤ 0) (hV : 0 ≤ V) (hbal : Phi1 * (v1 - V) + Phi2 * (v2 - V) = T) : T ≤ Phi1 * vmax := by
  have a : Phi1 * (v1 - V) ≤ Phi1 * vmax := by
    apply mul_le_mul_of_nonneg_left _ h1; linarith
  have b : Phi2 * (v2 - V) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos h2 (by linarith)
  linarith

theorem M4_dissipation_one_stream (Phi v V T : ℝ) (hP : 0 < Phi) (hT : 0 < T) (hbal : Phi * (v - V) = T) :
    (1 / 2) * Phi * (v - V) ^ 2 = T ^ 2 / (2 * Phi) ∧ 0 < (1 / 2) * Phi * (v - V) ^ 2 := by
  have hP0 : Phi ≠ 0 := ne_of_gt hP
  have hu : v - V = T / Phi := by rw [eq_div_iff hP0]; linarith
  refine ⟨by rw [hu]; field_simp, ?_⟩
  rw [hu]; positivity

theorem M5_mass_budget (Phi1 Philaw T vmax : ℝ) (hvm : 0 < vmax) (hreq : T ≤ Phi1 * vmax)
    (hshort : Philaw * vmax < T) : Philaw < Phi1 := by
  have : Philaw * vmax < Phi1 * vmax := lt_of_lt_of_le hshort hreq
  exact lt_of_mul_lt_mul_right this hvm.le

theorem M6_deleted_momentum (T : ℝ) (hT : 0 < T) : (0 : ℝ) - T < 0 := by linarith

end MSE1
