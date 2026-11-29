/-
QSG4 algebra certificate (2026-11-20), lane closure_2026_11_19/QSG4_fold_seed_escape_routes.
Certifies algebra (closed forms, identities, inequalities the lane's numbers rest on), not physics, and no number or
label. kappa = 1/2 FITTED; not theory closed.
  E1a  the K(Q) part is a Gamma = 2 polytrope: with rho0 = mu^2 (Q - 1) / K and p = K rho0^2 / (2 mu^2),
       (mu^2 / 2K)(Q^2 - 1) = rho0 + p (energy density) and (mu^2 / 2K)(Q - 1)^2 = p (pressure)
  E1b  K / (2 mu^2) = 2 pi G / mu^2 at K = 4 pi G; length unit sqrt(2 pi / mu^2) = sqrt(2 pi) / mu; Newtonian (n = 1)
       radius pi sqrt(K_p / 2 pi) = pi / mu at K_p = 2 pi / mu^2
  E1c  M_max(mu) = C c^2 / (G mu) and mu_need(M) = C c^2 / (G M) are inverse; mu_need(M) M = C c^2 / G
  E1d  a hole of mass M needs M_max(mu) <= M, which holds iff mu >= C c^2 / (G M)
  E1e  M_max(mu) in [M_lo, M_hi] iff mu in W = [C c^2 / (G M_hi), C c^2 / (G M_lo)]
  E1f  compactness logic: m <= C_s r with C_s < 1/2, or 2 m <= (8/9) r (Buchdahl), gives 2 m < r (no horizon)
  E1g  host: the share Omega_d / (Omega_d + Omega_b) of M_h reaches M_max iff M_h >= M_max (Omega_d + Omega_b) / Omega_d
  E1h  K1 floor: M_seed >= M_lo and 0 < M_b <= M_b,max give f = M_seed / M_b >= M_lo / M_b,max, so f M33 > lim
       whenever (M_lo / M_b,max) M33 > lim
  E1i  the law's interpolation: g_N (1/2 + sqrt(1/4 + a0 / g_N)) = (g_N + sqrt(g_N^2 + 4 g_N a0)) / 2
  E2a  flux cap: for every real E, 0 <= a0 |E| / (a0 + |E|) < a0 (a0 > 0)
  E2b  the cap a0 x / (a0 + x) is nondecreasing in x >= 0
  E2c  Gauss on a partitioned closed surface: |K P| <= a0 on every patch gives
       (sum f_i A_i) / (4 pi G) <= a0 (sum A_i) / (4 pi G)
  E2d  sphere: a0 (4 pi R^2) / (4 pi G) = a0 R^2 / G; its compactness G (a0 R^2 / G) / (R c^2) = a0 R / c^2
  E2e  cap at R_S = 2 G M / c^2 equals M (4 G a0 M / c^4); it reaches M iff M >= c^4 / (4 G a0)
  E2f  sinking: N (-log(1 - eps)) >= 2 log(R_L / R_t) gives (1 - eps)^N <= (R_t / R_L)^2, i.e. the amplitude
       R_L sqrt(1 - eps)^N after N passages is at most R_t
  E3a  strong shock: T_post(v) = a v^2 inverts v_shock(T) = sqrt(T / a)
  E3b  trigger: v_shock(T_req) <= dv iff T_req <= T_post(dv)
  E3c  trigger ratio: (dv / v_shock(T_req))^2 = T_post(dv) / T_req
  E3d  shape factor: dv R4 / (e r_b) >= v_trig iff e <= e_need = R4 dv / (r_b v_trig)
-/
import Mathlib

open Real

theorem qsg4_E1a_polytrope (mu K Q : ℝ) (hmu : mu ≠ 0) (hK : K ≠ 0) :
    (mu ^ 2 / (2 * K)) * (Q ^ 2 - 1)
        = mu ^ 2 * (Q - 1) / K + K * (mu ^ 2 * (Q - 1) / K) ^ 2 / (2 * mu ^ 2)
      ∧ (mu ^ 2 / (2 * K)) * (Q - 1) ^ 2 = K * (mu ^ 2 * (Q - 1) / K) ^ 2 / (2 * mu ^ 2) := by
  constructor
  · field_simp; ring
  · field_simp

theorem qsg4_E1b_units (G mu : ℝ) (hmu : 0 < mu) :
    (4 * π * G) / (2 * mu ^ 2) = 2 * π * G / mu ^ 2
      ∧ sqrt (2 * π / mu ^ 2) = sqrt (2 * π) / mu
      ∧ π * sqrt ((2 * π / mu ^ 2) / (2 * π)) = π / mu := by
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

theorem qsg4_E1c_inverse (C c G M : ℝ) (hC : 0 < C) (hc : 0 < c) (hG : 0 < G) (hM : 0 < M) :
    C * c ^ 2 / (G * (C * c ^ 2 / (G * M))) = M
      ∧ (C * c ^ 2 / (G * M)) * M = C * c ^ 2 / G := by
  have h1 : C * c ^ 2 ≠ 0 := by positivity
  constructor
  · field_simp
  · field_simp

theorem qsg4_E1d_hole_needs (C c G M mu : ℝ) (_hC : 0 < C) (_hc : 0 < c) (hG : 0 < G) (hM : 0 < M)
    (hmu : 0 < mu) :
    C * c ^ 2 / (G * mu) ≤ M ↔ C * c ^ 2 / (G * M) ≤ mu := by
  have h1 : 0 < G * mu := mul_pos hG hmu
  have h2 : 0 < G * M := mul_pos hG hM
  rw [div_le_iff₀ h1, div_le_iff₀ h2]
  rw [show M * (G * mu) = mu * (G * M) by ring]

theorem qsg4_E1e_window (C c G Mlo Mhi mu : ℝ) (_hC : 0 < C) (_hc : 0 < c) (hG : 0 < G)
    (hlo : 0 < Mlo) (hhi : 0 < Mhi) (hmu : 0 < mu) :
    (Mlo ≤ C * c ^ 2 / (G * mu) ∧ C * c ^ 2 / (G * mu) ≤ Mhi)
      ↔ (C * c ^ 2 / (G * Mhi) ≤ mu ∧ mu ≤ C * c ^ 2 / (G * Mlo)) := by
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

theorem qsg4_E1f_no_horizon (m r Cs : ℝ) (hr : 0 < r) :
    (Cs < 1 / 2 → m ≤ Cs * r → 2 * m < r) ∧ (2 * m ≤ 8 / 9 * r → 2 * m < r) := by
  constructor
  · intro hCs hm
    nlinarith [mul_lt_mul_of_pos_right hCs hr]
  · intro hb
    linarith

theorem qsg4_E1g_host (Od Ob Mh Mm : ℝ) (hd : 0 < Od) (hb : 0 < Ob) :
    Mm ≤ Od / (Od + Ob) * Mh ↔ Mm * (Od + Ob) / Od ≤ Mh := by
  have hs : 0 < Od + Ob := by linarith
  rw [div_mul_eq_mul_div, le_div_iff₀ hs, div_le_iff₀ hd, mul_comm Od Mh]

theorem qsg4_E1h_K1_floor (Ms Mb Mlo Mbmax M33 lim : ℝ) (hlo : 0 < Mlo) (hMs : Mlo ≤ Ms) (hMb : 0 < Mb)
    (hMbmax : Mb ≤ Mbmax) (hM33 : 0 < M33) (hkill : lim < Mlo / Mbmax * M33) :
    Mlo / Mbmax ≤ Ms / Mb ∧ lim < Ms / Mb * M33 := by
  have hB : 0 < Mbmax := lt_of_lt_of_le hMb hMbmax
  have h1 : Mlo / Mbmax ≤ Ms / Mb := by
    rw [div_le_div_iff₀ hB hMb]
    nlinarith [mul_le_mul hMs hMbmax hMb.le (by linarith : (0 : ℝ) ≤ Ms)]
  exact ⟨h1, by nlinarith [mul_le_mul_of_nonneg_right h1 hM33.le]⟩

theorem qsg4_E1i_nu (gN a0 : ℝ) (hg : 0 < gN) (ha : 0 ≤ a0) :
    gN * (1 / 2 + sqrt (1 / 4 + a0 / gN)) = (gN + sqrt (gN ^ 2 + 4 * gN * a0)) / 2 := by
  have h : gN ^ 2 + 4 * gN * a0 = (2 * gN) ^ 2 * (1 / 4 + a0 / gN) := by
    field_simp; ring
  rw [h, sqrt_mul (sq_nonneg _), sqrt_sq (by linarith)]
  ring

theorem qsg4_E2a_flux_cap (a0 E : ℝ) (ha : 0 < a0) :
    0 ≤ a0 * |E| / (a0 + |E|) ∧ a0 * |E| / (a0 + |E|) < a0 := by
  have hE : 0 ≤ |E| := abs_nonneg E
  have hden : 0 < a0 + |E| := by linarith
  constructor
  · positivity
  · rw [div_lt_iff₀ hden]
    nlinarith [mul_pos ha ha]

theorem qsg4_E2b_cap_monotone (a0 x y : ℝ) (ha : 0 < a0) (hx : 0 ≤ x) (hxy : x ≤ y) :
    a0 * x / (a0 + x) ≤ a0 * y / (a0 + y) := by
  have h1 : 0 < a0 + x := by linarith
  have h2 : 0 < a0 + y := by linarith
  rw [div_le_div_iff₀ h1 h2]
  nlinarith [mul_nonneg (sq_nonneg a0) (sub_nonneg.2 hxy)]

theorem qsg4_E2c_gauss {ι : Type*} (s : Finset ι) (f A : ι → ℝ) (a0 G : ℝ) (hG : 0 < G)
    (hA : ∀ i ∈ s, 0 ≤ A i) (hf : ∀ i ∈ s, f i ≤ a0) :
    (∑ i ∈ s, f i * A i) / (4 * π * G) ≤ a0 * (∑ i ∈ s, A i) / (4 * π * G) := by
  have hpos : 0 < 4 * π * G := by positivity
  rw [div_le_div_iff_of_pos_right hpos, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right (hf i hi) (hA i hi)

theorem qsg4_E2d_sphere (a0 G R c : ℝ) (hG : 0 < G) (hR : 0 < R) (hc : 0 < c) :
    a0 * (4 * π * R ^ 2) / (4 * π * G) = a0 * R ^ 2 / G
      ∧ G * (a0 * R ^ 2 / G) / (R * c ^ 2) = a0 * R / c ^ 2 := by
  have hpi : 0 < π := pi_pos
  have h4 : (4 * π * G) ≠ 0 := by positivity
  constructor
  · rw [div_eq_div_iff h4 hG.ne']
    ring
  · field_simp

theorem qsg4_E2e_cap_at_RS (a0 G M c : ℝ) (ha : 0 < a0) (hG : 0 < G) (hM : 0 < M) (hc : 0 < c) :
    a0 * (2 * G * M / c ^ 2) ^ 2 / G = M * (4 * G * a0 * M / c ^ 4)
      ∧ (M ≤ a0 * (2 * G * M / c ^ 2) ^ 2 / G ↔ c ^ 4 / (4 * G * a0) ≤ M) := by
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

theorem qsg4_E2f_sinking (eps RL Rt : ℝ) (N : ℕ) (_he0 : 0 < eps) (he1 : eps < 1) (hRt : 0 < Rt)
    (hRL : 0 < RL) (hN : 2 * log (RL / Rt) ≤ (N : ℝ) * (-log (1 - eps))) :
    (1 - eps) ^ N ≤ (Rt / RL) ^ 2 := by
  have h1 : 0 < 1 - eps := by linarith
  have hlhs : 0 < (1 - eps) ^ N := pow_pos h1 N
  have hrhs : 0 < (Rt / RL) ^ 2 := by positivity
  rw [← log_le_log_iff hlhs hrhs, log_pow, log_pow, log_div hRt.ne' hRL.ne']
  rw [log_div hRL.ne' hRt.ne'] at hN
  push_cast
  linarith

theorem qsg4_E3a_shock (a T : ℝ) (ha : 0 < a) (hT : 0 ≤ T) : a * sqrt (T / a) ^ 2 = T := by
  rw [sq_sqrt (div_nonneg hT ha.le)]
  field_simp

theorem qsg4_E3b_trigger (a T dv : ℝ) (ha : 0 < a) (hT : 0 ≤ T) (hdv : 0 ≤ dv) :
    sqrt (T / a) ≤ dv ↔ T ≤ a * dv ^ 2 := by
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

theorem qsg4_E3c_ratio (a T dv : ℝ) (ha : 0 < a) (hT : 0 < T) :
    (dv / sqrt (T / a)) ^ 2 = a * dv ^ 2 / T := by
  rw [div_pow, sq_sqrt (div_nonneg hT.le ha.le)]
  field_simp

theorem qsg4_E3d_shape (dv R4 e rb vt : ℝ) (he : 0 < e) (hrb : 0 < rb) (hvt : 0 < vt) :
    vt ≤ dv * R4 / (e * rb) ↔ e ≤ R4 * dv / (rb * vt) := by
  rw [le_div_iff₀ (mul_pos he hrb), le_div_iff₀ (mul_pos hrb hvt)]
  constructor <;> intro h <;> linarith
