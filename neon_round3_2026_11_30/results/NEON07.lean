/-
NEON07 algebra certificate. Lane: tests of Gemini Neon's three class-wide closure claims,
folder neon_push/work/NEON07_three_class_closures. Written 2026-11-30 with the lane.
It certifies only algebraic steps the lane uses; not the physics, and no number, label or verdict.
Part A
  vacuum_identities: from d/dp Kc_h(psi(p),p) = Khh psi' + Khp = 0 and U'' = Khp psi' + Kpp (the chain rule on the
     vacuum), Khp = -Khh psi' and Kpp - U'' = Khh psi'^2.
  det_before_Phi: the (a, w) Hessian after eliminating delta p has det Khh (1 + Z W'')/D, D = W'' - Khh psi'^2.
  health_implies_D_pos: UV health with Phi eliminated (0 < 1/D + Z < 1, (1 + Z W'')/D > 0, W'' > 0) forces D > 0,
     so Neon's line D > 0 is necessary (not sufficient).
  line_Z0: at Z = 0, 0 < 1/D < 1 iff 1 < D (the UV line); Fprime: W'' - 1 = s(2-s)/(1-s)^2.
  cap_neon: (a0/(mu (1-s))) s / (a0 s/(1-s)) = 1/mu.
Part B
  cauchy_schwarz_eta: q^2 < K and alpha^2 < K give |q alpha| < K.
  enclosed_positive: M_b > 0, M_ph, M_d >= 0, eta, zeta < 1 give M_b + (1-eta) M_ph + (1-zeta) M_d > 0.
  frw_neutral: c q (Q - 1) = 0 with c, q /= 0 gives Q = 1.
Part C
  quartic_discriminant: 4 x y < (x + y + z)^2 for x, y >= 0, z > 0.
  gap_speed_ratio: (K/zeta) / (1/((mu^2/K) zeta)) = mu^2.
  wall: m <= 1/T, R/T <= cL, cL = m/mu (all positive) give mu <= 1/R.
  div_term_static: beta >= K R^2, 0 < r <= R give 2 beta/(K r^2) >= 2.
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem vacuum_identities (Khh Khp Kpp Upp psi1 : ℝ) (h1 : Khh * psi1 + Khp = 0)
    (h2 : Upp = Khp * psi1 + Kpp) : Khp = -(Khh * psi1) ∧ Kpp - Upp = Khh * psi1 ^ 2 := by
  have e : Khp = -(Khh * psi1) := by linarith
  refine ⟨e, ?_⟩
  rw [h2, e]
  ring

theorem det_before_Phi (Khh ps Wl Z D : ℝ) (hW : Wl = D + Khh * ps ^ 2) (hD : D ≠ 0) :
    (1 / D + Z) * (Khh + (Khh * ps) ^ 2 / D) - ((-(Khh * ps)) / D) ^ 2 = Khh * (1 + Z * Wl) / D := by
  rw [hW]
  field_simp
  ring

theorem health_implies_D_pos (D Z W : ℝ) (hD : D ≠ 0) (hW : 0 < W) (h1 : 0 < 1 / D + Z)
    (h2 : 1 / D + Z < 1) (h3 : 0 < (1 + Z * W) / D) : 0 < D := by
  by_contra h
  have hDn : D < 0 := lt_of_le_of_ne (not_lt.mp h) hD
  have hinv : 1 / D < 0 := one_div_neg.mpr hDn
  have hZ : 0 < Z := by linarith
  have hnum : 0 < 1 + Z * W := by have := mul_pos hZ hW; linarith
  have : (1 + Z * W) / D < 0 := div_neg_of_pos_of_neg hnum hDn
  linarith

theorem line_Z0 (D : ℝ) (h1 : 0 < 1 / D) (h2 : 1 / D < 1) : 1 < D := by
  have hD : 0 < D := one_div_pos.mp h1
  have : 1 / D * D < 1 * D := mul_lt_mul_of_pos_right h2 hD
  rw [one_div_mul_cancel (ne_of_gt hD)] at this
  linarith

theorem line_Z0_conv (D : ℝ) (h : 1 < D) : 0 < 1 / D ∧ 1 / D < 1 := by
  have hD : 0 < D := by linarith
  refine ⟨one_div_pos.mpr hD, ?_⟩
  rw [div_lt_one hD]
  exact h

theorem Fprime (s : ℝ) (hs : 1 - s ≠ 0) : 1 / (1 - s) ^ 2 - 1 = s * (2 - s) / (1 - s) ^ 2 := by
  field_simp
  ring

theorem cap_neon (a0 mu s : ℝ) (ha : a0 ≠ 0) (hm : mu ≠ 0) (hs : s ≠ 0) (h1 : 1 - s ≠ 0) :
    (a0 / (mu * (1 - s))) * s / (a0 * s / (1 - s)) = 1 / mu := by
  field_simp

theorem cauchy_schwarz_eta (q a K : ℝ) (hK : 0 < K) (hq : q ^ 2 < K) (ha : a ^ 2 < K) : |q * a| < K := by
  have hsq : (q * a) ^ 2 < K ^ 2 := by
    rw [mul_pow]
    have h0 : 0 ≤ q ^ 2 := sq_nonneg q
    have h0' : 0 ≤ a ^ 2 := sq_nonneg a
    nlinarith
  exact abs_lt_of_sq_lt_sq hsq hK.le

theorem enclosed_positive (Mb Mph Md eta zeta : ℝ) (hb : 0 < Mb) (hp : 0 ≤ Mph) (hd : 0 ≤ Md)
    (he : eta < 1) (hz : zeta < 1) : 0 < Mb + (1 - eta) * Mph + (1 - zeta) * Md := by
  have h1 : 0 ≤ (1 - eta) * Mph := mul_nonneg (by linarith) hp
  have h2 : 0 ≤ (1 - zeta) * Md := mul_nonneg (by linarith) hd
  linarith

theorem frw_neutral (c q Q : ℝ) (hc : c ≠ 0) (hq : q ≠ 0) (h : c * q * (Q - 1) = 0) : Q = 1 := by
  have hcq : c * q ≠ 0 := mul_ne_zero hc hq
  have : Q - 1 = 0 := by
    rcases mul_eq_zero.mp h with h' | h'
    · exact absurd h' hcq
    · exact h'
  linarith

theorem quartic_discriminant (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 < z) :
    4 * x * y < (x + y + z) ^ 2 := by
  nlinarith [sq_nonneg (x - y), mul_nonneg hx hz.le, mul_nonneg hy hz.le, sq_pos_of_pos hz]

theorem gap_speed_ratio (K zeta mu : ℝ) (hK : K ≠ 0) (hz : zeta ≠ 0) (hm : mu ≠ 0) :
    (K / zeta) / (1 / ((mu ^ 2 / K) * zeta)) = mu ^ 2 := by
  field_simp

theorem wall (m cL mu R T : ℝ) (hT : 0 < T) (hR : 0 < R) (hmu : 0 < mu)
    (h1 : m ≤ 1 / T) (h2 : R / T ≤ cL) (h3 : cL * mu = m) : mu ≤ 1 / R := by
  have hA : mu * (R / T) ≤ 1 / T := by
    calc mu * (R / T) ≤ mu * cL := mul_le_mul_of_nonneg_left h2 hmu.le
      _ = m := by rw [mul_comm]; exact h3
      _ ≤ 1 / T := h1
  have hB : mu * R ≤ 1 := by
    have := mul_le_mul_of_nonneg_right hA hT.le
    have e1 : mu * (R / T) * T = mu * R := by field_simp
    have e2 : 1 / T * T = 1 := by field_simp
    rw [e1, e2] at this
    exact this
  rw [le_div_iff₀ hR]
  exact hB

theorem div_term_static (beta K R r : ℝ) (hK : 0 < K) (hr : 0 < r) (hrR : r ≤ R) (hb : K * R ^ 2 ≤ beta) :
    2 ≤ 2 * beta / (K * r ^ 2) := by
  have hr2 : r ^ 2 ≤ R ^ 2 := by nlinarith
  have hden : 0 < K * r ^ 2 := by positivity
  rw [le_div_iff₀ hden]
  nlinarith
