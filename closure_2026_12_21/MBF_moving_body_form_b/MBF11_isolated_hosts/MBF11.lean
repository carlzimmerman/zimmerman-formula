/-
MBF11 (part B, open lane): the push on a galaxy's charge from distant structure, and the exposure chain of the
bound for the Milky Way on the graded reading (the actual field 1.191329e-12 m/s^2, Carl's decision 2026-11-12).
Premises, visible as hypotheses: the force law D v_tau/Dt = -grad phi + grad Xi, D v_b/Dt = -grad phi
(V3_FULL_PICTURE lines 53-56); the baryons' centre of mass at release falls at -grad phi_ext (U1 T3); the hold and
Poisson equations (lines 54-55); record numbers G = 6.674e-11, census 6.6814e10 Msun, Msun = 1.989e30 kg,
kpc = 3.0857e19 m, Gyr = 3.15576e16 s, t_f = 2.3 sqrt(2 r / g). Lean certifies that the conclusions follow, not the
premises. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Build: cd fable_independent_2026/lean_2026 && nice -n 10 lake env lean <absolute path of this file>
-/
import Mathlib

namespace MBF11

section Push
variable {V : Type*} [AddCommGroup V]

/-- A1: a charge element accelerates at grad Xi - grad phi, a baryon at -grad phi; their difference is grad Xi. -/
theorem point_identity (gXi gPhi : V) : (gXi - gPhi) - (-gPhi) = gXi := by abel

/-- A2: against the baryons' centre of mass (falling at -grad phi_ext), with the galaxy's internal part held
(grad Xi_int = grad phi_int), the push on the charge is grad Xi_ext. -/
theorem push_is_grad_xi_ext (gXiI gXiE gPhiI gPhiE : V) (held : gXiI = gPhiI) :
    ((gXiI + gXiE) - (gPhiI + gPhiE)) - (-gPhiE) = gXiE := by
  subst held; abel

/-- A3: a distant source whose charge is held at the galaxy (Xi_ext = phi_ext + C): the push is grad phi_ext, and
the distant source exerts no force on the charge itself (T3). -/
theorem held_source (gXiI gXiE gPhiI gPhiE : V) (held : gXiI = gPhiI) (hE : gXiE = gPhiE) :
    ((gXiI + gXiE) - (gPhiI + gPhiE)) - (-gPhiE) = gPhiE ∧ gXiE - gPhiE = 0 := by
  subst held; subst hE; constructor <;> abel

/-- A4: a distant source whose charge is not held there (Xi_ext = phi_ext + s.x + C): the push is grad phi_ext + s,
still grad Xi_ext. -/
theorem unheld_source (gXiI gXiE gPhiI gPhiE s : V) (held : gXiI = gPhiI) (hE : gXiE = gPhiE + s) :
    ((gXiI + gXiE) - (gPhiI + gPhiE)) - (-gPhiE) = gPhiE + s := by
  subst held; subst hE; abel

/-- no push exactly when there is no external field in |grad Xi| -/
theorem push_zero_iff (gXiI gXiE gPhiI gPhiE : V) (held : gXiI = gPhiI) :
    ((gXiI + gXiE) - (gPhiI + gPhiE)) - (-gPhiE) = 0 ↔ gXiE = 0 := by
  rw [push_is_grad_xi_ext gXiI gXiE gPhiI gPhiE held]

end Push

/-- A5: the size of the push equals the size of the external field that enters c(|grad Xi|). -/
theorem push_norm {V : Type*} [NormedAddCommGroup V] (gXiI gXiE gPhiI gPhiE : V) (held : gXiI = gPhiI) :
    ‖((gXiI + gXiE) - (gPhiI + gPhiE)) - (-gPhiE)‖ = ‖gXiE‖ := by
  rw [push_is_grad_xi_ext gXiI gXiE gPhiI gPhiE held]

/-- A6b: in the held state Xi = phi + C, Poisson minus hold is the law div[(1 - c) grad phi] = 4 pi G rho_b, for any
kernel c (the regime acts here, not in the push). -/
theorem held_state_law (lapPhi Dc Dmu rb rt k : ℝ) (hP : lapPhi = k * (rb + rt)) (hH : k * rt = Dc)
    (hlin : Dmu = lapPhi - Dc) : Dmu = k * rb := by
  rw [hlin, hP, ← hH]; ring

/-- U1 T3: a unit of baryons and bound charge, with the distant field acting on the baryons only, falls at
g Mb / (Mb + Mtau). -/
theorem fall_rate {Mb Mt g a F : ℝ} (hMb : 0 < Mb) (hMt : 0 ≤ Mt)
    (h1 : Mb * a = Mb * g - F) (h2 : Mt * a = F) : a = g * Mb / (Mb + Mt) := by
  have hs : 0 < Mb + Mt := by linarith
  have : (Mb + Mt) * a = Mb * g := by linarith
  field_simp; linarith

/-- with the held charge the calibration's static state carries (55.66 M_b canonical, 67.28 M_b alt), the unit falls
at less than 1/50 of g -/
theorem unit_slow {Mb Mt g a F : ℝ} (hMb : 0 < Mb) (hg : 0 < g) (hMt : 55 * Mb ≤ Mt)
    (h1 : Mb * a = Mb * g - F) (h2 : Mt * a = F) : a < g / 50 := by
  have hMt0 : 0 ≤ Mt := by nlinarith
  rw [fall_rate hMb hMt0 h1 h2]
  have hs : 0 < Mb + Mt := by linarith
  rw [div_lt_div_iff₀ hs (by norm_num : (0:ℝ) < 50)]
  nlinarith

section Chain
/-- record numbers (SI) -/
noncomputable def Gn : ℝ := 6674 / 10 ^ 14
noncomputable def Msun : ℝ := 1989 * 10 ^ 27
noncomputable def Mcensus : ℝ := 66814 * 10 ^ 6 * Msun
noncomputable def kpc : ℝ := 30857 * 10 ^ 15
noncomputable def Gyr : ℝ := 315576 * 10 ^ 11
noncomputable def gX : ℝ := 1191329 / 10 ^ 18
noncomputable def cf : ℝ := 23 / 10

/-- exposure from the total mass: M(<R) <= M_tot and G M_tot < g R^2 give g_bar(R) = G M(<R) / R^2 < g -/
theorem exposed_of_total {G Mr Mt g R : ℝ} (hG : 0 < G) (hR : 0 < R) (hM : Mr ≤ Mt) (h : G * Mt < g * R ^ 2) :
    G * Mr / R ^ 2 < g := by
  have hR2 : 0 < R ^ 2 := by positivity
  rw [div_lt_iff₀ hR2]; nlinarith

/-- in time, squared: t_f = c sqrt(2 R / g) <= T iff c^2 (2 R / g) <= T^2 (for T >= 0) -/
theorem in_time_iff {c R g T : ℝ} (hc : 0 ≤ c) (hRg : 0 ≤ 2 * R / g) (hT : 0 ≤ T) :
    c * Real.sqrt (2 * R / g) ≤ T ↔ c ^ 2 * (2 * R / g) ≤ T ^ 2 := by
  have h0 : 0 ≤ c * Real.sqrt (2 * R / g) := mul_nonneg hc (Real.sqrt_nonneg _)
  have hsq : (c * Real.sqrt (2 * R / g)) ^ 2 = c ^ 2 * (2 * R / g) := by
    rw [mul_pow, Real.sq_sqrt hRg]
  rw [← hsq]
  exact (pow_le_pow_iff_left₀ h0 hT (by norm_num)).symm

/-- the edge with the census total: 88 kpc < sqrt(G M / g_X) < 89 kpc -/
theorem mw_edge : (88 * kpc) ^ 2 < Gn * Mcensus / gX ∧ Gn * Mcensus / gX < (89 * kpc) ^ 2 := by
  unfold Gn Mcensus Msun gX kpc; constructor <;> norm_num

/-- the drain's reach: r_T(10 Gyr) = g_X T^2 / (2 c^2) lies in (363, 364) kpc, r_T(3 Gyr) in (32, 33) kpc -/
theorem mw_reach : 363 * kpc < gX * (10 * Gyr) ^ 2 / (2 * cf ^ 2) ∧ gX * (10 * Gyr) ^ 2 / (2 * cf ^ 2) < 364 * kpc ∧
    32 * kpc < gX * (3 * Gyr) ^ 2 / (2 * cf ^ 2) ∧ gX * (3 * Gyr) ^ 2 / (2 * cf ^ 2) < 33 * kpc := by
  unfold gX Gyr cf kpc; refine ⟨?_, ?_, ?_, ?_⟩ <;> norm_num

/-- PLT1's outermost halo-star row (200 kpc) and satellite row (273 kpc), and 100 kpc: exposed (with the total mass)
and in time at 10 Gyr -/
theorem mw_rows_exposed (R : ℝ) (hR : R = 100 ∨ R = 200 ∨ R = 273) :
    Gn * Mcensus < gX * (R * kpc) ^ 2 ∧ cf ^ 2 * (2 * (R * kpc) / gX) ≤ (10 * Gyr) ^ 2 := by
  unfold Gn Mcensus Msun gX kpc cf Gyr
  rcases hR with h | h | h <;> subst h <;> constructor <;> norm_num

/-- ... and not in time at 3 Gyr (at 100 kpc already) -/
theorem mw_not_in_three : (3 * Gyr) ^ 2 < cf ^ 2 * (2 * (100 * kpc) / gX) := by
  unfold gX Gyr cf kpc; norm_num

/-- the DR4 curve's last bin (26.9 kpc, below 27 kpc) lies inside the edge: G M_tot / (27 kpc)^2 > g_X by a margin
that the census mass inside 27 kpc keeps (needs M(<27 kpc) > 0.0942 M_tot) -/
theorem mw_dr4_inside : gX * (27 * kpc) ^ 2 < Gn * (942 / 10000 * Mcensus) := by
  unfold Gn Mcensus Msun gX kpc; norm_num

end Chain

end MBF11

#print axioms MBF11.point_identity
#print axioms MBF11.push_is_grad_xi_ext
#print axioms MBF11.held_source
#print axioms MBF11.unheld_source
#print axioms MBF11.push_zero_iff
#print axioms MBF11.push_norm
#print axioms MBF11.held_state_law
#print axioms MBF11.fall_rate
#print axioms MBF11.unit_slow
#print axioms MBF11.exposed_of_total
#print axioms MBF11.in_time_iff
#print axioms MBF11.mw_edge
#print axioms MBF11.mw_reach
#print axioms MBF11.mw_rows_exposed
#print axioms MBF11.mw_not_in_three
#print axioms MBF11.mw_dr4_inside
