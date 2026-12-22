/-
MBF13: the co-falling sum rule of FROZEN_CRITERIA_SUM_RULE_ADDENDUM.md, its edge value, the far-zone and unheld-host
cases, the relative accelerations of (b), the drift of (c), and the arithmetic behind the door words of (a).
Premises, visible as hypotheses: momentum of the co-falling unit with the host acting on the baryons only (C1, C5; MBF4
U1 T3); the near-zone pull of the unit is G (M_b + M_D)/r^2 (C7: the layer has no net mass); at r_t,law
(M_b + M_D)/M_b = 1/mu_e (MBF4 CF4, C10); the AQUAL relation mu_e g = g_N is a hypothesis; the sealed band edges and the
published values are the numbers printed in mbf13_g12.out. Lean certifies that conclusions follow, not the premises.
The door lemmas certify only the distance from the form B band against the 3-sigma line; the votes themselves also read
the halo distance and MWB1's label, which the scorer computed (mbf13_g12.out).
Information only; mu_K = 0; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Build: cd fable_independent_2026/lean_2026 && lake env lean ../../closure_2026_12_21/MBF_moving_body_form_b/MBF13_sum_rule/MBF13.lean
-/
import Mathlib

namespace MBF13

/-- C1: the unit's fall rate from momentum, the host pulling the baryons only -/
theorem fall_rate (Mb MD g A : ℝ) (hMb : 0 < Mb) (hMD : 0 ≤ MD)
    (hmom : (Mb + MD) * A = Mb * g) : A = g * Mb / (Mb + MD) := by
  have h : Mb + MD ≠ 0 := (by linarith : (0 : ℝ) < Mb + MD).ne'
  rw [eq_div_iff h]; linarith [hmom]

/-- C9: the sum rule, near-zone monopole: (G_eff/G)(A/g) = 1 for any carried charge -/
theorem sum_rule (Mb MD g A : ℝ) (hMb : 0 < Mb) (hMD : 0 ≤ MD) (hg : 0 < g)
    (hmom : (Mb + MD) * A = Mb * g) : ((Mb + MD) / Mb) * (A / g) = 1 := by
  rw [div_mul_div_comm, div_eq_one_iff_eq (mul_pos hMb hg).ne']; exact hmom

/-- C9, inside the carried sphere: the product at separation s is (M_b + M_D(<s))/(M_b + M_D) and never exceeds 1 -/
theorem sum_rule_inside (Mb MD MDs g A : ℝ) (hMb : 0 < Mb) (hs0 : 0 ≤ MDs) (hs : MDs ≤ MD) (hg : 0 < g)
    (hmom : (Mb + MD) * A = Mb * g) : ((Mb + MDs) / Mb) * (A / g) ≤ 1 := by
  have hpos : 0 < Mb + MD := by linarith
  have hApos : 0 < A := by nlinarith [mul_pos hMb hg]
  rw [div_mul_div_comm, div_le_one (mul_pos hMb hg)]
  nlinarith [hmom, hApos, hs]

/-- C10: at r_t,law, (M_b + M_D)/M_b = 1/mu_e, so the unit falls at mu_e g -/
theorem edge (Mb MD g A mue : ℝ) (hMb : 0 < Mb) (hmue : 0 < mue)
    (hB : (Mb + MD) / Mb = 1 / mue) (hmom : (Mb + MD) * A = Mb * g) : A = mue * g := by
  rw [div_eq_div_iff hMb.ne' hmue.ne'] at hB
  have h : Mb * (A - mue * g) = 0 := by linear_combination (-A) * hB + mue * hmom
  rcases mul_eq_zero.mp h with h1 | h1
  · exact absurd h1 hMb.ne'
  · linarith

/-- C10: law S at the edge, x^2 = y (1 + x): the isolated boost x/y equals 1/mu(x) = (1 + x)/x -/
theorem edge_boost (x y : ℝ) (hx : 0 < x) (hy : 0 < y) (hS : x ^ 2 = y * (1 + x)) : x / y = (1 + x) / x := by
  rw [div_eq_div_iff hy.ne' hx.ne']; linear_combination hS

/-- C10: mu(g/a0) g = g^2/(a0 + g), the Newtonian field of a host obeying law S at the body's place -/
theorem mu_g_newtonian (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) : (g / a0) / (1 + g / a0) * g = g ^ 2 / (a0 + g) := by
  have h2 : a0 + g ≠ 0 := (by linarith : (0 : ℝ) < a0 + g).ne'
  have h3 : a0 ≠ 0 := ha.ne'
  field_simp

/-- step 4: with the AQUAL relation mu_e g = g_N as a hypothesis, A is the host's Newtonian, baryons-only field -/
theorem edge_newtonian (A g mue gN : ℝ) (hA : A = mue * g) (haq : mue * g = gN) : A = gN := by rw [hA, haq]

/-- C11: the layer pulls the baryons at mu_e g; momentum asks g/B; they agree iff B = 1/mu_e -/
theorem steady_only_at_edge (g mue B : ℝ) (hg : 0 < g) (hmue : 0 < mue) (hB : 0 < B) :
    mue * g = g / B ↔ B = 1 / mue := by
  rw [eq_div_iff hB.ne', eq_div_iff hmue.ne']
  constructor
  · intro h
    have h2 : g * (B * mue - 1) = 0 := by linear_combination h
    rcases mul_eq_zero.mp h2 with h3 | h3
    · exact absurd h3 hg.ne'
    · linarith
  · intro h; linear_combination g * h

/-- C12: the layer's dipole must obey d^2p/dt^2 = M_b g - (M_b + M_D) mu_e g; zero at the edge -/
theorem rigid_at_edge (Mb MD g mue : ℝ) (hE : (Mb + MD) * mue = Mb) : Mb * g - (Mb + MD) * mue * g = 0 := by
  rw [hE]; ring

/-- C5 as a ring identity: the first-order AQUAL stress on a far sphere, T_zj n_j linearised in dphi = (p1, p2, p3) about
the uniform field G0 (mu_e = mu(G0), mu'_e = mup, F' = mu/2), is G0 [mu_e grad dphi.n + mu'_e G0 p3 n3]: the AQUAL flux
of dphi times G0, so the force is (AQUAL charge) x g. The linearisation itself is checked in mbf13_sumrule.py (C5). -/
theorem linear_stress (mue mup G0 p1 p2 p3 n1 n2 n3 : ℝ) :
    mue * (G0 * (p1 * n1 + p2 * n2 + p3 * n3) + G0 * p3 * n3) + mup * p3 * G0 * G0 * n3 - (mue / 2) * (2 * G0 * p3) * n3
      = G0 * (mue * (p1 * n1 + p2 * n2 + p3 * n3) + mup * G0 * p3 * n3) := by ring

/-- C8: far zone along the host field, product (1/mu_e)(1/B) = 1 iff B = 1/mu_e -/
theorem far_along (mue B : ℝ) (hmue : 0 < mue) (hB : 0 < B) : (1 / mue) * (1 / B) = 1 ↔ B = 1 / mue := by
  rw [div_mul_div_comm, one_mul, div_eq_one_iff_eq (mul_pos hmue hB).ne', eq_div_iff hmue.ne']
  constructor <;> intro h <;> linear_combination (-1 : ℝ) * h

/-- C13: a host that also pulls the carried charge (A = g) gives the product (M_b + M_D)/M_b, above 1 when M_D > 0 -/
theorem unheld_host (Mb MD g : ℝ) (hMb : 0 < Mb) (hMD : 0 < MD) (hg : 0 < g) :
    ((Mb + MD) / Mb) * (g / g) = (Mb + MD) / Mb ∧ 1 < (Mb + MD) / Mb := by
  refine ⟨by rw [div_self hg.ne', mul_one], ?_⟩
  rw [one_lt_div hMb]; linarith

/-- (b) two co-falling bodies with the same boost: relative acceleration G (M_1 + M_2)/d^2 -/
theorem pair_equal (G M1 M2 B d : ℝ) (hB : 0 < B) (hd : 0 < d) :
    G * M2 * B / (B * d ^ 2) + G * M1 * B / (B * d ^ 2) = G * (M1 + M2) / d ^ 2 := by
  have hd2 : d ^ 2 ≠ 0 := pow_ne_zero 2 hd.ne'
  rw [← add_div, div_eq_div_iff (mul_ne_zero hB.ne' hd2) hd2]; ring

/-- (b) small near large: A = (G M_L/d^2) B_L/B_s, which is G M_L/d^2 when B_s = B_L -/
theorem small_near_large (G ML BL Bs d : ℝ) (hBs : 0 < Bs) (hd : 0 < d) (hE : Bs = BL) :
    G * ML * BL / (Bs * d ^ 2) = G * ML / d ^ 2 := by
  have hBL : BL ≠ 0 := hE ▸ hBs.ne'
  have hd2 : d ^ 2 ≠ 0 := pow_ne_zero 2 hd.ne'
  rw [hE, div_eq_div_iff (mul_ne_zero hBL hd2) hd2]; ring

/-- (c) the shed stars' acceleration relative to the progenitor, g (1/B_star - 1/B_prog), vanishes iff the boosts agree -/
theorem drift_zero_iff (g Bs Bp : ℝ) (hg : 0 < g) (hs : 0 < Bs) (hp : 0 < Bp) :
    g * (1 / Bs - 1 / Bp) = 0 ↔ Bs = Bp := by
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h1 | h1
    · exact absurd h1 hg.ne'
    · have : 1 / Bs = 1 / Bp := by linarith
      rw [div_eq_div_iff hs.ne' hp.ne'] at this; linarith
  · intro h; rw [h]; ring

/-! Door arithmetic. k is the speed factor; k^2 B = 1 for the literal reading, k = 1/gamma_v for the corrected one.
Band edges: the sealed RMv band's at_s maximum or minimum (cfg553_predictions.json), scaled by k. -/

/-- canonical, B = 1: Dillamore's V(20) = 214.9 +- 3.5 is 2.88 sigma above the band top 204.819, inside the 3 line -/
theorem dill_canonical_B1 : (214.9 - 204.81918297264804 : ℝ) / 3.5 < 3 := by norm_num

/-- canonical, literal B_min = 1.0425: the scaled top is below 204.4, so Dillamore is beyond 3 sigma (4.09 printed) -/
theorem dill_canonical_literal (k : ℝ) (hk : 0 < k) (hkk : k ^ 2 * 1.0425 = 1) :
    3 ≤ (214.9 - 204.81918297264804 * k) / 3.5 := by
  have : k ≤ 0.98 := by nlinarith
  rw [le_div_iff₀ (by norm_num)]; nlinarith

/-- alt, literal B_min = 1.0601: Dillamore stays inside the 3 line (2.57 printed) -/
theorem dill_alt_literal (k : ℝ) (hk : 0 < k) (hkk : k ^ 2 * 1.0601 = 1) :
    (214.9 - 212.01094470382762 * k) / 3.5 < 3 := by
  have : 0.97 < k := by nlinarith
  rw [div_lt_iff₀ (by norm_num)]; nlinarith

/-- alt, B = 1: Brooks cut 1, V(50) = 169.499 +- 3.041, is 4.70 sigma below the band floor 183.794 -/
theorem brooks_alt_B1 : 3 ≤ (183.79421927874995 - 169.499 : ℝ) / 3.041 := by norm_num

/-- alt, literal: Brooks cut 1 moves inside the 3 line (2.96 printed): the margin is 0.04 sigma -/
theorem brooks_alt_literal (k : ℝ) (hk : 0 < k) (hkk : k ^ 2 * 1.0601 = 1) :
    (183.79421927874995 * k - 169.499) / 3.041 < 3 := by
  have : k < 0.9715 := by nlinarith
  rw [div_lt_iff₀ (by norm_num)]; nlinarith

/-- corrected (POST HOC), k = 1/gamma_v: Dillamore beyond 3 sigma on both footings (5.27 and 4.26 printed) -/
theorem dill_corrected :
    3 ≤ (214.9 - 204.81918297264804 / 1.0425 : ℝ) / 3.5 ∧ 3 ≤ (214.9 - 212.01094470382762 / 1.0601 : ℝ) / 3.5 := by
  norm_num

/-- corrected (POST HOC), alt: Brooks cut 1 inside the 3 line (1.27 printed) -/
theorem brooks_alt_corrected : (183.79421927874995 / 1.0601 - 169.499 : ℝ) / 3.041 < 3 := by norm_num

/-- the record's row rule: a row goes against form B only if every published vote cast on it is against -/
def rowAgainst (l : List Bool) : Bool := !l.isEmpty && l.all id

/-- P2_V20 on canonical (Monari one radius, Monari curve, Dillamore): not against at B = 1, against at both B_min readings,
so the door word is DOOR-SHUT-BY-SUM-RULE there; on alt literal (against, not, not) it is not against, and P5_V50
(Brooks cuts 1-3: against x3 at B = 1, then not, against, against) stops being against: DOOR-OPEN on alt literal -/
theorem door_rows :
    rowAgainst [true, true, false] = false ∧ rowAgainst [true, true, true] = true ∧
    rowAgainst [true, false, false] = false ∧ rowAgainst [false, true, true] = false := by decide

end MBF13

#print axioms MBF13.fall_rate
#print axioms MBF13.sum_rule
#print axioms MBF13.sum_rule_inside
#print axioms MBF13.edge
#print axioms MBF13.edge_boost
#print axioms MBF13.mu_g_newtonian
#print axioms MBF13.edge_newtonian
#print axioms MBF13.steady_only_at_edge
#print axioms MBF13.rigid_at_edge
#print axioms MBF13.linear_stress
#print axioms MBF13.far_along
#print axioms MBF13.unheld_host
#print axioms MBF13.pair_equal
#print axioms MBF13.small_near_large
#print axioms MBF13.drift_zero_iff
#print axioms MBF13.dill_canonical_B1
#print axioms MBF13.dill_canonical_literal
#print axioms MBF13.dill_alt_literal
#print axioms MBF13.brooks_alt_B1
#print axioms MBF13.brooks_alt_literal
#print axioms MBF13.dill_corrected
#print axioms MBF13.brooks_alt_corrected
#print axioms MBF13.door_rows
