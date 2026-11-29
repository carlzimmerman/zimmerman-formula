/-
QSG4 mutation twin (2026-11-20): each theorem is a false variant of the one of the same letter in QSG4.lean (one
factor, sign, exponent or inequality changed), with the certificate's proof kept, so each MUST fail.
Certifies nothing. kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

open Real

-- M_E1a: the pressure without the factor 2 (false for Q /= 1)
theorem qsg4_M_E1a_polytrope (mu K Q : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) :
    (mu ^ 2 / (2 * K)) * (Q ^ 2 - 1)
        = mu ^ 2 * (Q - 1) / K + K * (mu ^ 2 * (Q - 1) / K) ^ 2 / (2 * mu ^ 2)
      ∧ (mu ^ 2 / (2 * K)) * (Q - 1) ^ 2 = K * (mu ^ 2 * (Q - 1) / K) ^ 2 / mu ^ 2 := by
  constructor
  · field_simp; ring
  · field_simp

-- M_E1b: the Newtonian radius doubled
theorem qsg4_M_E1b_units (G mu : ℝ) (hmu : 0 < mu) :
    (4 * π * G) / (2 * mu ^ 2) = 2 * π * G / mu ^ 2
      ∧ sqrt (2 * π / mu ^ 2) = sqrt (2 * π) / mu
      ∧ π * sqrt ((2 * π / mu ^ 2) / (2 * π)) = 2 * π / mu := by
  have hpi : 0 < π := pi_pos
  have hm2 : 0 < mu ^ 2 := by positivity
  refine ⟨?_, ?_, ?_⟩
  · rw [div_eq_div_iff (by positivity) hm2.ne']
    ring
  · rw [sqrt_div' _ (sq_nonneg mu), sqrt_sq hmu.le]
  · have h : (2 * π / mu ^ 2) / (2 * π) = 1 / mu ^ 2 := by
      field_simp
    rw [h, sqrt_div' _ (sq_nonneg mu), sqrt_one, sqrt_sq hmu.le]
    ring

-- M_E1c: M_max(mu_need M) = M^2
theorem qsg4_M_E1c_inverse (C c G M : ℝ) (hC : 0 < C) (hc : 0 < c) (hG : 0 < G) (hM : 0 < M) :
    C * c ^ 2 / (G * (C * c ^ 2 / (G * M))) = M ^ 2
      ∧ (C * c ^ 2 / (G * M)) * M = C * c ^ 2 / G := by
  have h1 : C * c ^ 2 ≠ 0 := by positivity
  constructor
  · field_simp
  · field_simp

-- M_E1d: the hole condition with the mu inequality reversed
theorem qsg4_M_E1d_hole_needs (C c G M mu : ℝ) (_hC : 0 < C) (_hc : 0 < c) (hG : 0 < G) (hM : 0 < M)
    (hmu : 0 < mu) :
    C * c ^ 2 / (G * mu) ≤ M ↔ mu ≤ C * c ^ 2 / (G * M) := by
  have h1 : 0 < G * mu := mul_pos hG hmu
  have h2 : 0 < G * M := mul_pos hG hM
  rw [div_le_iff₀ h1, div_le_iff₀ h2]
  rw [show M * (G * mu) = mu * (G * M) by ring]

-- M_E1e: the window with its ends swapped
theorem qsg4_M_E1e_window (C c G Mlo Mhi mu : ℝ) (_hC : 0 < C) (_hc : 0 < c) (hG : 0 < G)
    (hlo : 0 < Mlo) (hhi : 0 < Mhi) (hmu : 0 < mu) :
    (Mlo ≤ C * c ^ 2 / (G * mu) ∧ C * c ^ 2 / (G * mu) ≤ Mhi)
      ↔ (C * c ^ 2 / (G * Mlo) ≤ mu ∧ mu ≤ C * c ^ 2 / (G * Mhi)) := by
  have h1 : 0 < G * mu := mul_pos hG hmu
  have h2 : 0 < G * Mlo := mul_pos hG hlo
  have h3 : 0 < G * Mhi := mul_pos hG hhi
  have a : Mlo ≤ C * c ^ 2 / (G * mu) ↔ mu ≤ C * c ^ 2 / (G * Mlo) := by
    rw [le_div_iff₀ h1, le_div_iff₀ h2]
    rw [show Mlo * (G * mu) = mu * (G * Mlo) by ring]
  have b : C * c ^ 2 / (G * mu) ≤ Mhi ↔ C * c ^ 2 / (G * Mhi) ≤ mu := by
    rw [div_le_iff₀ h1, div_le_iff₀ h3]
    rw [show Mhi * (G * mu) = mu * (G * Mhi) by ring]
  rw [a, b]
  exact And.comm

-- M_E1f: compactness bound C_s < 1 does not exclude a horizon
theorem qsg4_M_E1f_no_horizon (m r Cs : ℝ) (hr : 0 < r) :
    (Cs < 1 → m ≤ Cs * r → 2 * m < r) ∧ (2 * m ≤ 8 / 9 * r → 2 * m < r) := by
  constructor
  · intro hCs hm
    nlinarith [mul_lt_mul_of_pos_right hCs hr]
  · intro hb
    linarith

-- M_E1g: host mass divided by Omega_b instead of Omega_d
theorem qsg4_M_E1g_host (Od Ob Mh Mm : ℝ) (hd : 0 < Od) (hb : 0 < Ob) :
    Mm ≤ Od / (Od + Ob) * Mh ↔ Mm * (Od + Ob) / Ob ≤ Mh := by
  have hs : 0 < Od + Ob := by linarith
  rw [div_mul_eq_mul_div, le_div_iff₀ hs, div_le_iff₀ hd, mul_comm Od Mh]

-- M_E1h: the K1 floor with the inequality reversed
theorem qsg4_M_E1h_K1_floor (Ms Mb Mlo Mbmax M33 lim : ℝ) (hlo : 0 < Mlo) (hMs : Mlo ≤ Ms) (hMb : 0 < Mb)
    (hMbmax : Mb ≤ Mbmax) (hM33 : 0 < M33) (hkill : lim < Mlo / Mbmax * M33) :
    Ms / Mb ≤ Mlo / Mbmax ∧ lim < Ms / Mb * M33 := by
  have hB : 0 < Mbmax := lt_of_lt_of_le hMb hMbmax
  have h1 : Ms / Mb ≤ Mlo / Mbmax := by
    rw [div_le_div_iff₀ hB hMb]
    nlinarith [mul_le_mul hMs hMbmax hMb.le (by linarith : (0 : ℝ) ≤ Ms)]
  exact ⟨h1, by nlinarith [mul_le_mul_of_nonneg_right h1 hM33.le]⟩

-- M_E1i: the root with 2 g_N a0 in place of 4 g_N a0
theorem qsg4_M_E1i_nu (gN a0 : ℝ) (hg : 0 < gN) (ha : 0 ≤ a0) :
    gN * (1 / 2 + sqrt (1 / 4 + a0 / gN)) = (gN + sqrt (gN ^ 2 + 2 * gN * a0)) / 2 := by
  have h : gN ^ 2 + 4 * gN * a0 = (2 * gN) ^ 2 * (1 / 4 + a0 / gN) := by
    field_simp; ring
  rw [h, sqrt_mul (sq_nonneg _), sqrt_sq (by linarith)]
  ring

-- M_E2a: the cap is not below a0 / 2
theorem qsg4_M_E2a_flux_cap (a0 E : ℝ) (ha : 0 < a0) :
    0 ≤ a0 * |E| / (a0 + |E|) ∧ a0 * |E| / (a0 + |E|) < a0 / 2 := by
  have hE : 0 ≤ |E| := abs_nonneg E
  have hden : 0 < a0 + |E| := by linarith
  constructor
  · positivity
  · rw [div_lt_iff₀ hden]
    nlinarith [mul_pos ha ha]

-- M_E2b: the cap is not nonincreasing
theorem qsg4_M_E2b_cap_monotone (a0 x y : ℝ) (ha : 0 < a0) (hx : 0 ≤ x) (hxy : x ≤ y) :
    a0 * y / (a0 + y) ≤ a0 * x / (a0 + x) := by
  have h1 : 0 < a0 + x := by linarith
  have h2 : 0 < a0 + y := by linarith
  rw [div_le_div_iff₀ h1 h2]
  nlinarith [mul_nonneg (sq_nonneg a0) (sub_nonneg.2 hxy)]

-- M_E2c: Gauss bound with 8 pi G on the right
theorem qsg4_M_E2c_gauss {ι : Type*} (s : Finset ι) (f A : ι → ℝ) (a0 G : ℝ) (hG : 0 < G)
    (hA : ∀ i ∈ s, 0 ≤ A i) (hf : ∀ i ∈ s, f i ≤ a0) :
    (∑ i ∈ s, f i * A i) / (4 * π * G) ≤ a0 * (∑ i ∈ s, A i) / (8 * π * G) := by
  have hpos : 0 < 4 * π * G := by positivity
  rw [div_le_div_iff_of_pos_right hpos, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right (hf i hi) (hA i hi)

-- M_E2d: the sphere's cap halved
theorem qsg4_M_E2d_sphere (a0 G R c : ℝ) (hG : 0 < G) (hR : 0 < R) (hc : 0 < c) :
    a0 * (4 * π * R ^ 2) / (4 * π * G) = a0 * R ^ 2 / (2 * G)
      ∧ G * (a0 * R ^ 2 / G) / (R * c ^ 2) = a0 * R / c ^ 2 := by
  have hpi : 0 < π := pi_pos
  have h4 : (4 * π * G) ≠ 0 := by positivity
  have h2G : (2 * G) ≠ 0 := by positivity
  constructor
  · rw [div_eq_div_iff h4 h2G]
    ring
  · field_simp

-- M_E2e: the cap threshold c^4 / (2 G a0)
theorem qsg4_M_E2e_cap_at_RS (a0 G M c : ℝ) (ha : 0 < a0) (hG : 0 < G) (hM : 0 < M) (hc : 0 < c) :
    a0 * (2 * G * M / c ^ 2) ^ 2 / G = M * (4 * G * a0 * M / c ^ 4)
      ∧ (M ≤ a0 * (2 * G * M / c ^ 2) ^ 2 / G ↔ c ^ 4 / (2 * G * a0) ≤ M) := by
  have e : a0 * (2 * G * M / c ^ 2) ^ 2 / G = M * (4 * G * a0 * M / c ^ 4) := by
    field_simp; ring
  have h4 : 0 < 4 * G * a0 := by positivity
  have hc4 : 0 < c ^ 4 := by positivity
  refine ⟨e, ?_⟩
  rw [e, div_le_iff₀ h4, show M * (4 * G * a0 * M / c ^ 4) = 4 * G * a0 * M * M / c ^ 4 by ring,
    le_div_iff₀ hc4]
  constructor
  · intro h
    nlinarith
  · intro h
    nlinarith

-- M_E2f: the amplitude bound with (R_t / R_L)^3
theorem qsg4_M_E2f_sinking (eps RL Rt : ℝ) (N : ℕ) (_he0 : 0 < eps) (he1 : eps < 1) (hRt : 0 < Rt)
    (hRL : 0 < RL) (hN : 2 * log (RL / Rt) ≤ (N : ℝ) * (-log (1 - eps))) :
    (1 - eps) ^ N ≤ (Rt / RL) ^ 3 := by
  have h1 : 0 < 1 - eps := by linarith
  have hlhs : 0 < (1 - eps) ^ N := pow_pos h1 N
  have hrhs : 0 < (Rt / RL) ^ 3 := by positivity
  rw [← log_le_log_iff hlhs hrhs, log_pow, log_pow, log_div hRt.ne' hRL.ne']
  rw [log_div hRL.ne' hRt.ne'] at hN
  push_cast
  linarith

-- M_E3a: T_post(v_shock T) = 2 T
theorem qsg4_M_E3a_shock (a T : ℝ) (ha : 0 < a) (hT : 0 ≤ T) : a * sqrt (T / a) ^ 2 = 2 * T := by
  rw [sq_sqrt (div_nonneg hT ha.le)]
  field_simp

-- M_E3b: trigger with dv in place of dv^2
theorem qsg4_M_E3b_trigger (a T dv : ℝ) (ha : 0 < a) (hT : 0 ≤ T) (hdv : 0 ≤ dv) :
    sqrt (T / a) ≤ dv ↔ T ≤ a * dv := by
  have hs := sq_sqrt (div_nonneg hT ha.le)
  constructor
  · intro h
    have h2 := mul_self_le_mul_self (sqrt_nonneg (T / a)) h
    have h3 : T / a ≤ dv ^ 2 := by nlinarith
    rw [div_le_iff₀ ha] at h3
    linarith
  · intro h
    have h2 : T / a ≤ dv ^ 2 := by
      rw [div_le_iff₀ ha]
      linarith
    calc sqrt (T / a) ≤ sqrt (dv ^ 2) := sqrt_le_sqrt h2
      _ = dv := sqrt_sq hdv

-- M_E3c: ratio squared over T^2
theorem qsg4_M_E3c_ratio (a T dv : ℝ) (ha : 0 < a) (hT : 0 < T) :
    (dv / sqrt (T / a)) ^ 2 = a * dv ^ 2 / T ^ 2 := by
  rw [div_pow, sq_sqrt (div_nonneg hT.le ha.le)]
  field_simp

-- M_E3d: e_need with v_trig in the numerator
theorem qsg4_M_E3d_shape (dv R4 e rb vt : ℝ) (he : 0 < e) (hrb : 0 < rb) (hvt : 0 < vt) :
    vt ≤ dv * R4 / (e * rb) ↔ e ≤ R4 * dv * vt / rb := by
  rw [le_div_iff₀ (mul_pos he hrb), le_div_iff₀ (mul_pos hrb hvt)]
  constructor <;> intro h <;> linarith
