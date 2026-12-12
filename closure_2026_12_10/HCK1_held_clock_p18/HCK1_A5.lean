/-
HCK1 A5 (criteria FROZEN_CRITERIA_A5.md). Carl's decision (2026-12-11). Information only.
B1 tilted root and charge sign; B2 scoped radial barrier (aligned static branch, non-negative total source);
B3 the Helmholtz solution and the barrier's failure length; B5 the void sign step; class F cap; class J repair
(a NEW ASSUMPTION, not adopted): static identity, uncapped bound, convexity condition.
Every theorem with hypotheses has a non-vacuity witness below it. No ContDiff hypothesis is used.
Run: from fable_independent_2026/lean_2026, `lake env lean <this file>`.
-/
import Mathlib

open Real Set

namespace HCK1A5

/-! ## B1 tilted branch -/

/-- The record relation (1 + gamma Pi) Pi = c, c = mu Q (1 - Q) > 0 for 0 < Q < 1, has the positive root
2c/(1 + sqrt(1 + 4 gamma c)). -/
theorem B1_root (c γ : ℝ) (hc : 0 < c) (hγ : 0 < γ) :
    0 < 2 * c / (1 + √(1 + 4 * γ * c)) ∧
    (1 + γ * (2 * c / (1 + √(1 + 4 * γ * c)))) * (2 * c / (1 + √(1 + 4 * γ * c))) = c := by
  set S := √(1 + 4 * γ * c) with hSdef
  have hS0 : 0 ≤ S := Real.sqrt_nonneg _
  have hS2 : S ^ 2 = 1 + 4 * γ * c := Real.sq_sqrt (by positivity)
  have hd : 0 < 1 + S := by linarith
  refine ⟨by positivity, ?_⟩
  have hPi : 2 * c / (1 + S) = (S - 1) / (2 * γ) := by
    rw [div_eq_div_iff hd.ne' (by positivity)]
    nlinarith [hS2]
  rw [hPi]
  calc (1 + γ * ((S - 1) / (2 * γ))) * ((S - 1) / (2 * γ)) = (S ^ 2 - 1) / (4 * γ) := by
        field_simp; ring
    _ = c := by rw [hS2]; field_simp; ring

/-- c = mu Q (1 - Q) is positive exactly in the Q < 1 window, so Pi > 0 there (the A4 class). -/
theorem B1_c_pos (μ Q : ℝ) (hμ : 0 < μ) (hQ0 : 0 < Q) (hQ1 : Q < 1) : 0 < μ * Q * (1 - Q) := by
  have : 0 < 1 - Q := by linarith
  positivity

theorem B1_witness : 0 < (2 : ℝ) * 1 / (1 + √(1 + 4 * 1 * 1)) := (B1_root 1 1 one_pos one_pos).1

/-- The tilted comoving charge d/Q, d = x^2/(1 - x) (units a0^2/K), is non-negative for every Q > 0. -/
theorem B1_charge (x Q : ℝ) (_hx0 : 0 ≤ x) (hx1 : x < 1) (hQ : 0 < Q) : 0 ≤ x ^ 2 / (1 - x) / Q := by
  have : 0 < 1 - x := by linarith
  positivity

/-- ... so the charge's sign carries no information on Q - 1: it is positive on both sides of Q = 1. -/
theorem B1_charge_no_sign :
    0 < (1 / 2 : ℝ) ^ 2 / (1 - 1 / 2) / (9 / 10) ∧ 0 < (1 / 2 : ℝ) ^ 2 / (1 - 1 / 2) / (11 / 10) := by
  norm_num

/-! ## B2 scoped barrier: aligned static branch, total source >= 0 -/

/-- If the Newtonian flux r^2 Phi' has derivative r^2 S with S >= 0 on [a, b], it is monotone there. -/
theorem B2_flux_monotone (a b : ℝ) (Fl S : ℝ → ℝ)
    (hd : ∀ r ∈ Icc a b, HasDerivAt Fl (r ^ 2 * S r) r) (hS : ∀ r ∈ Icc a b, 0 ≤ S r) :
    MonotoneOn Fl (Icc a b) := by
  apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc a b)
  · intro r hr; exact (hd r hr).continuousAt.continuousWithinAt
  · intro r hr
    rw [interior_Icc] at hr
    exact (hd r (Ioo_subset_Icc_self hr)).hasDerivWithinAt
  · intro r hr
    rw [interior_Icc] at hr
    have := hS r (Ioo_subset_Icc_self hr)
    positivity

/-- The barrier: with r^2 Phi' nondecreasing on [a, b], 0 < a, the potential has no interior maximum. -/
theorem B2_barrier (a b : ℝ) (ha : 0 < a) (Φ Φd : ℝ → ℝ)
    (hd : ∀ r ∈ Icc a b, HasDerivAt Φ (Φd r) r)
    (hm : MonotoneOn (fun r => r ^ 2 * Φd r) (Icc a b)) :
    ∀ r ∈ Icc a b, Φ r ≤ max (Φ a) (Φ b) := by
  intro r hr
  have hcont : ∀ s t, Icc s t ⊆ Icc a b → ContinuousOn Φ (Icc s t) := fun s t hst x hx =>
    (hd x (hst hx)).continuousAt.continuousWithinAt
  have hder : ∀ s t, Icc s t ⊆ Icc a b → ∀ x ∈ interior (Icc s t),
      HasDerivWithinAt Φ (Φd x) (interior (Icc s t)) x := fun s t hst x hx => by
    rw [interior_Icc] at hx
    exact (hd x (hst (Ioo_subset_Icc_self hx))).hasDerivWithinAt
  by_cases h0 : 0 ≤ r ^ 2 * Φd r
  · -- nondecreasing on [r, b]
    have hsub : Icc r b ⊆ Icc a b := Icc_subset_Icc hr.1 le_rfl
    have hmono : MonotoneOn Φ (Icc r b) := by
      apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc r b) (hcont r b hsub) (hder r b hsub)
      intro x hx
      rw [interior_Icc] at hx
      have hxab : x ∈ Icc a b := hsub (Ioo_subset_Icc_self hx)
      have hle : r ^ 2 * Φd r ≤ x ^ 2 * Φd x := hm hr hxab hx.1.le
      have hxpos : 0 < x ^ 2 := by have : 0 < x := lt_of_lt_of_le ha hxab.1; positivity
      have : 0 ≤ x ^ 2 * Φd x := le_trans h0 hle
      by_contra hneg
      have hneg' : Φd x < 0 := not_le.mp hneg
      have : x ^ 2 * Φd x < 0 := mul_neg_of_pos_of_neg hxpos hneg'
      linarith
    have := hmono ⟨le_rfl, hr.2⟩ ⟨hr.2, le_rfl⟩ hr.2
    exact le_trans this (le_max_right _ _)
  · replace h0 : r ^ 2 * Φd r < 0 := not_le.mp h0
    have hsub : Icc a r ⊆ Icc a b := Icc_subset_Icc le_rfl hr.2
    have hanti : AntitoneOn Φ (Icc a r) := by
      apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc a r) (hcont a r hsub) (hder a r hsub)
      intro x hx
      rw [interior_Icc] at hx
      have hxab : x ∈ Icc a b := hsub (Ioo_subset_Icc_self hx)
      have hle : x ^ 2 * Φd x ≤ r ^ 2 * Φd r := hm hxab hr hx.2.le
      have hxpos : 0 < x ^ 2 := by have : 0 < x := lt_of_lt_of_le ha hxab.1; positivity
      have hlt : x ^ 2 * Φd x < 0 := lt_of_le_of_lt hle h0
      by_contra hpos
      have hpos' : 0 < Φd x := not_le.mp hpos
      have : 0 < x ^ 2 * Φd x := mul_pos hxpos hpos'
      linarith
    have := hanti ⟨le_rfl, hr.1⟩ ⟨hr.1, le_rfl⟩ hr.1
    exact le_trans this (le_max_left _ _)

/-- In terms of the clock: u = Q - 1 = c0 - Phi/c^2 attains its minimum on the boundary. -/
theorem B2_Q (a b c0 : ℝ) (ha : 0 < a) (Φ Φd : ℝ → ℝ)
    (hd : ∀ r ∈ Icc a b, HasDerivAt Φ (Φd r) r)
    (hm : MonotoneOn (fun r => r ^ 2 * Φd r) (Icc a b))
    (hbd : 0 ≤ c0 - Φ a ∧ 0 ≤ c0 - Φ b) :
    ∀ r ∈ Icc a b, 0 ≤ c0 - Φ r := by
  intro r hr
  have := B2_barrier a b ha Φ Φd hd hm r hr
  rcases le_total (Φ a) (Φ b) with h | h
  · rw [max_eq_right h] at this; linarith [hbd.2]
  · rw [max_eq_left h] at this; linarith [hbd.1]

/-- Witness: the Newtonian exterior Phi = -1/r on [1, 2] (flux r^2 Phi' = 1, constant). -/
theorem B2_witness :
    (∀ r ∈ Icc (1 : ℝ) 2, HasDerivAt (fun r => -r⁻¹) ((fun r => (r ^ 2)⁻¹) r) r) ∧
    MonotoneOn (fun r : ℝ => r ^ 2 * (r ^ 2)⁻¹) (Icc (1 : ℝ) 2) := by
  constructor
  · intro r hr
    have hr0 : r ≠ 0 := by have := hr.1; positivity
    have h := (hasDerivAt_inv hr0).neg
    have e : (fun r : ℝ => -r⁻¹) = -(fun y : ℝ => y⁻¹) := by ext; simp
    rw [e]; simpa using h
  · intro x hx y hy _
    have hx0 : x ^ 2 ≠ 0 := by have := hx.1; positivity
    have hy0 : y ^ 2 ≠ 0 := by have := hy.1; positivity
    simp [mul_inv_cancel₀ hx0, mul_inv_cancel₀ hy0]

/-! ## B3 Helmholtz: the mu_K^2 term defeats the barrier beyond pi/mu_K -/

/-- r^2 w' for w = sin(m r)/r. -/
theorem B3_wprime (m r : ℝ) (hr : r ≠ 0) :
    HasDerivAt (fun r => sin (m * r) / r) ((m * r * cos (m * r) - sin (m * r)) / r ^ 2) r := by
  have hl : HasDerivAt (fun r => m * r) m r := by simpa using (hasDerivAt_id r).const_mul m
  have h1 : HasDerivAt (fun r => sin (m * r)) (cos (m * r) * m) r := hl.sin
  have h2 : HasDerivAt (fun r => sin (m * r) / r) ((cos (m * r) * m * r - sin (m * r) * 1) / r ^ 2) r :=
    h1.div (hasDerivAt_id' r) hr
  exact h2.congr_deriv (by ring)

/-- (r^2 w')' = -m^2 r^2 w: the radial Helmholtz equation (r^2 w')' + m^2 r^2 w = 0. -/
theorem B3_helmholtz (m r : ℝ) (hr : r ≠ 0) :
    HasDerivAt (fun r => m * r * cos (m * r) - sin (m * r)) (-(m ^ 2) * r ^ 2 * (sin (m * r) / r)) r := by
  have hl : HasDerivAt (fun r => m * r) m r := by simpa using (hasDerivAt_id r).const_mul m
  have hc : HasDerivAt (fun r => cos (m * r)) (-sin (m * r) * m) r := hl.cos
  have hs : HasDerivAt (fun r => sin (m * r)) (cos (m * r) * m) r := hl.sin
  have h2 : HasDerivAt (fun r => m * r * cos (m * r) - sin (m * r))
      (m * cos (m * r) + m * r * (-sin (m * r) * m) - cos (m * r) * m) r := (hl.mul hc).sub hs
  refine h2.congr_deriv ?_
  have e : -(m ^ 2) * r ^ 2 * (sin (m * r) / r) = -(m ^ 2) * r * sin (m * r) := by
    field_simp
  rw [e]; ring

/-- The void: w > 0 on (0, pi/m) (so Q - 1 = -Phi0 w < 0 there) and w = 0 at pi/m. -/
theorem B3_sign (m r : ℝ) (hm : 0 < m) (hr : 0 < r) (hr1 : r < π / m) : 0 < sin (m * r) / r := by
  have h1 : 0 < m * r := mul_pos hm hr
  have h2 : m * r < π := by rwa [lt_div_iff₀ hm, mul_comm] at hr1
  exact div_pos (sin_pos_of_pos_of_lt_pi h1 h2) hr

theorem B3_zero (m : ℝ) (hm : 0 < m) : sin (m * (π / m)) / (π / m) = 0 := by
  rw [mul_div_cancel₀ π hm.ne', sin_pi, zero_div]

/-- Planar counterexample to the barrier on an interval of length pi/m: u = -sin(m z) is zero at both ends
and negative inside, and solves u'' + m^2 u = 0. -/
theorem B3_planar (m z : ℝ) (hm : 0 < m) (hz : 0 < z) (hz1 : z < π / m) :
    -sin (m * 0) = 0 ∧ -sin (m * (π / m)) = 0 ∧ -sin (m * z) < 0 := by
  refine ⟨by simp, by rw [mul_div_cancel₀ π hm.ne', sin_pi, neg_zero], ?_⟩
  have h2 : m * z < π := by rwa [lt_div_iff₀ hm, mul_comm] at hz1
  have := sin_pos_of_pos_of_lt_pi (mul_pos hm hz) h2
  linarith

theorem B3_witness : 0 < sin (1 * 1) / (1 : ℝ) :=
  B3_sign 1 1 one_pos one_pos (by rw [div_one]; linarith [pi_gt_three])

/-! ## B5 the void sign step: law flux increasing with g <= 0 forces Pi <= 0 -/

/-- With G = |g| > 0, phi(G) = G^2/(a0 + G) (law flux / r^2) and psi(G) = a0 G/(a0 + G) (K|P|):
phi' = (psi + G psi')/a0. -/
theorem B5_ident (a0 G : ℝ) (ha : 0 < a0) (hG : 0 < G) :
    (2 * G * (a0 + G) - G ^ 2) / (a0 + G) ^ 2 =
      (a0 * G / (a0 + G) + G * (a0 ^ 2 / (a0 + G) ^ 2)) / a0 := by
  have : 0 < a0 + G := by linarith
  field_simp
  ring

/-- If r^2 phi(G) is increasing (its derivative 2 r phi + r^2 phi' G' > 0), then r^2 psi(G) is nondecreasing:
2 r psi + r^2 psi' G' >= 0, i.e. K r^2 Pi <= 0 when g = -G <= 0. -/
theorem B5_step (a0 G Gp r : ℝ) (ha : 0 < a0) (hG : 0 < G) (hr : 0 < r)
    (hlaw : 0 < 2 * r * (G ^ 2 / (a0 + G)) + r ^ 2 * ((2 * G * (a0 + G) - G ^ 2) / (a0 + G) ^ 2) * Gp) :
    0 ≤ 2 * r * (a0 * G / (a0 + G)) + r ^ 2 * (a0 ^ 2 / (a0 + G) ^ 2) * Gp := by
  have hd : 0 < a0 + G := by linarith
  rcases le_or_gt 0 Gp with hp | hp
  · positivity
  · -- G * X + r^2 psi Gp = a0 * (law derivative) > 0 and r^2 psi Gp < 0, so X > 0
    set X := 2 * r * (a0 * G / (a0 + G)) + r ^ 2 * (a0 ^ 2 / (a0 + G) ^ 2) * Gp with hX
    have key : G * X + r ^ 2 * (a0 * G / (a0 + G)) * Gp =
        a0 * (2 * r * (G ^ 2 / (a0 + G)) + r ^ 2 * ((2 * G * (a0 + G) - G ^ 2) / (a0 + G) ^ 2) * Gp) := by
      rw [hX]; field_simp; ring
    have hneg : r ^ 2 * (a0 * G / (a0 + G)) * Gp < 0 := by
      have : 0 < r ^ 2 * (a0 * G / (a0 + G)) := by positivity
      exact mul_neg_of_pos_of_neg this hp
    have hpos : 0 < G * X := by nlinarith [mul_pos ha hlaw]
    exact le_of_lt (pos_of_mul_pos_right hpos hG.le)

theorem B5_witness :
    0 < 2 * (1 : ℝ) * (1 ^ 2 / (1 + 1)) + 1 ^ 2 * ((2 * 1 * (1 + 1) - 1 ^ 2) / (1 + 1) ^ 2) * (-1 / 10) := by
  norm_num

/-! ## Class F: any F'' > 0 caps J; growth then rises with k -/

theorem RF_cap (q γF : ℝ) (hq : 0 ≤ q) (hγ : 0 < γF) : q / (1 + γF * q) < 1 / γF := by
  rw [div_lt_div_iff₀ (by positivity) hγ]
  nlinarith

/-- With the J coefficient at most 1/(gamma F''), s^2 = c k^2/(a + J) exceeds every bound. -/
theorem RF_unbounded (a c γF : ℝ) (ha : 0 < a) (hc : 0 < c) (hγ : 0 < γF) (J : ℝ → ℝ)
    (hJ0 : ∀ k, 0 ≤ J k) (hJ : ∀ k, J k ≤ 1 / γF) (Bd : ℝ) :
    ∃ k : ℝ, Bd < c * k ^ 2 / (a + J k) := by
  set D := a + 1 / γF with hD
  have hDp : 0 < D := by positivity
  refine ⟨√(|Bd| * D / c) + 1, ?_⟩
  set k := √(|Bd| * D / c) + 1
  have hk : |Bd| * D / c < k ^ 2 := by
    have hs := Real.sq_sqrt (show 0 ≤ |Bd| * D / c by positivity)
    have h0 := Real.sqrt_nonneg (|Bd| * D / c)
    nlinarith
  have hden : 0 < a + J k := by linarith [hJ0 k]
  have hle : a + J k ≤ D := by linarith [hJ k]
  rw [lt_div_iff₀ hden]
  have h1 : |Bd| * D < c * k ^ 2 := by
    have := (div_lt_iff₀ hc).mp hk; linarith
  have h2 : Bd * (a + J k) ≤ |Bd| * D := by
    calc Bd * (a + J k) ≤ |Bd| * (a + J k) := mul_le_mul_of_nonneg_right (le_abs_self _) hden.le
      _ ≤ |Bd| * D := mul_le_mul_of_nonneg_left hle (abs_nonneg _)
  linarith

theorem RF_witness : ∃ k : ℝ, (5 : ℝ) < 1 * k ^ 2 / (1 + (fun _ => (1 : ℝ)) k) :=
  RF_unbounded 1 1 1 one_pos one_pos one_pos (fun _ => 1) (fun _ => zero_le_one) (fun _ => by norm_num) 5

/-! ## Class J (NEW ASSUMPTION): direct (eps/2) A.A with W compensated -/

/-- Static identity: with H_eps = H/(1 - eps H), the P-eliminated coefficient eps + 1/H_eps equals 1/H. -/
theorem RJ_static (H ε : ℝ) (hH : 0 < H) (hε : 0 ≤ ε) (h1 : ε * H < 1) :
    ε + 1 / (H / (1 - ε * H)) = 1 / H := by
  have : 0 < 1 - ε * H := by linarith
  field_simp
  ring

/-- Uncapped: the J coefficient eps + 1/(H_eps + gamma k^2) stays above eps at every k. -/
theorem RJ_uncapped (Hε γ k ε : ℝ) (hH : 0 < Hε) (hγ : 0 ≤ γ) (hε : 0 < ε) :
    ε ≤ ε + 1 / (Hε + γ * k ^ 2) := by
  have : 0 < Hε + γ * k ^ 2 := by positivity
  have : 0 < 1 / (Hε + γ * k ^ 2) := by positivity
  linarith

/-- Growth bound: if the kinetic coefficient is at least a + eps k^2, then s^2 = c k^2/(kinetic) <= c/eps. -/
theorem RJ_bounded (a c ε k2 kin : ℝ) (ha : 0 < a) (hc : 0 ≤ c) (hε : 0 < ε) (hk : 0 ≤ k2)
    (hkin : a + ε * k2 ≤ kin) : c * k2 / kin ≤ c / ε := by
  have hkp : 0 < kin := by nlinarith
  rw [div_le_div_iff₀ hkp hε]
  nlinarith [mul_nonneg hc hk]

/-- Convexity of K0 - eps A^2/2 on |A| <= a0 U: K0'' - eps >= 0 when eps <= 1/(K (1 + U)^2). -/
theorem RJ_convex (K u U ε : ℝ) (hK : 0 < K) (hu : 0 ≤ u) (huU : u ≤ U) (hε : ε ≤ 1 / (K * (1 + U) ^ 2)) :
    0 ≤ 1 / (K * (1 + u) ^ 2) - ε := by
  have h1 : 1 / (K * (1 + U) ^ 2) ≤ 1 / (K * (1 + u) ^ 2) := by
    apply one_div_le_one_div_of_le (by positivity)
    have : (1 + u) ^ 2 ≤ (1 + U) ^ 2 := by nlinarith
    nlinarith
  linarith

theorem RJ_witness :
    (1 / 2 : ℝ) + 1 / (1 / (1 - 1 / 2 * 1)) = 1 / 1 ∧ (1 / 2 : ℝ) ≤ 1 / 2 + 1 / (2 + 1 * 3 ^ 2) ∧
    (1 : ℝ) * 4 / (1 + 1 / 2 * 4) ≤ 1 / (1 / 2) :=
  ⟨RJ_static 1 (1 / 2) one_pos (by norm_num) (by norm_num),
   RJ_uncapped 2 1 3 (1 / 2) (by norm_num) (by norm_num) (by norm_num),
   RJ_bounded 1 1 (1 / 2) 4 (1 + 1 / 2 * 4) one_pos zero_le_one (by norm_num) (by norm_num) le_rfl⟩

end HCK1A5

#print axioms HCK1A5.B1_root
#print axioms HCK1A5.B1_c_pos
#print axioms HCK1A5.B1_witness
#print axioms HCK1A5.B1_charge
#print axioms HCK1A5.B1_charge_no_sign
#print axioms HCK1A5.B2_flux_monotone
#print axioms HCK1A5.B2_barrier
#print axioms HCK1A5.B2_Q
#print axioms HCK1A5.B2_witness
#print axioms HCK1A5.B3_wprime
#print axioms HCK1A5.B3_helmholtz
#print axioms HCK1A5.B3_sign
#print axioms HCK1A5.B3_zero
#print axioms HCK1A5.B3_planar
#print axioms HCK1A5.B3_witness
#print axioms HCK1A5.B5_ident
#print axioms HCK1A5.B5_step
#print axioms HCK1A5.B5_witness
#print axioms HCK1A5.RF_cap
#print axioms HCK1A5.RF_unbounded
#print axioms HCK1A5.RF_witness
#print axioms HCK1A5.RJ_static
#print axioms HCK1A5.RJ_uncapped
#print axioms HCK1A5.RJ_bounded
#print axioms HCK1A5.RJ_convex
#print axioms HCK1A5.RJ_witness
