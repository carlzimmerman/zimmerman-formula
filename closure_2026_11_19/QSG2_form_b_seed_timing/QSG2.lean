/-
QSG2 algebra certificate (2026-11-20).
Lane: closure_2026_11_19/QSG2_form_b_seed_timing (closed forms in qsg2_lib.py and FROZEN_CRITERIA.md).
This file certifies ALGEBRA only: the closed forms, identities and inequalities that the lane's pipeline rests on.
It does not certify physics (not the growth ODE's solution, not Sheth-Tormen, not CAMB), it contains no number of the
lane (no footing, a0, mu_K grid value, redshift, mass or temperature), and it certifies no label (no MET / TIED / line
word). kappa = 1/2 FITTED; not theory closed.

Growth to a target mass (log_M_reached in qsg2_lib.py)
  T1  log10(M_seed exp(D lambda dt / t_E)) = log10 M_seed + D lambda dt / (t_E ln 10)
  T2  MET rule: M_target <= M_seed exp(D dt / t_E) if and only if t_E ln(M_target / M_seed) <= D dt
  T3  the reached mass is monotone: a larger duty cycle and a longer growth time never lower it
The comoving cutoff k_c = mu a and the two growth-source brackets, q = k / (mu a)
  T4  POLY bracket 1 - q^2: positive iff k < k_c, zero at k = k_c, negative iff k > k_c
  T5  POLY bracket strictly decreasing in k >= 0, strictly increasing in mu (a colder clock cuts less)
  T6  TPA1 bracket 1 / (1 + q^2): in (0, 1], equal to 1 iff k = 0, equal to 1/2 at k = k_c, strictly decreasing in k
  T7  TPA1 bracket strictly increasing in mu for k > 0
  T8  ordering: 1 - q^2 <= 1 / (1 + q^2) for every real q (POLY never cuts less than TPA1)
  T9  the reference limit: 0 <= 1 - 1 / (1 + q^2) <= q^2 and |(1 - q^2) - 1| = q^2, so both brackets go to 1 as q -> 0
T_vir-mass scaling (T_vir, M_of_T, KA4)
  T10 the inversion: with T = A M^(2/3), M = (T / A)^(3/2) closes both ways
  T11 virial temperature T = mu m_p G M / (2 k_B r) with r^3 = 3 M / (4 pi Delta rho) gives
      3 (2 k_B)^3 T^3 = (mu m_p G)^3 M^2 (4 pi Delta rho), the M^(2/3) (Delta rho)^(1/3) scaling of BL01 eq. 26
Feeding bracket (stage D): Bondi radius r_B = G M / c_s^2 against r_M = sqrt(G M / a0)
  T12 g_N(r_B) / a0 = (r_M / r_B)^2 with g_N(r) = G M / r^2
  T13 r_B < r_M if and only if G M a0 < c_s^4, and (r_B / r_M)^2 = G M a0 / c_s^4
  T14 the law's isothermal arrangement sigma^2 = (1/2) sqrt(G M_b a0) gives sigma^4 = G M_b a0 / 4, and
      M_b = M_tot / (1 + omega_c / omega_b) = M_tot omega_b / (omega_b + omega_c)
-/
import Mathlib

open Real

theorem qsg2_T1 (Ms D lam dt tE : ℝ) (hMs : 0 < Ms) :
    logb 10 (Ms * exp (D * lam * dt / tE)) = logb 10 Ms + D * lam * dt / tE / log 10 := by
  unfold logb
  rw [log_mul hMs.ne' (exp_pos _).ne', log_exp]
  ring

theorem qsg2_T2 (Mt Ms D dt tE : ℝ) (hMt : 0 < Mt) (hMs : 0 < Ms) (htE : 0 < tE) :
    Mt ≤ Ms * exp (D * dt / tE) ↔ tE * log (Mt / Ms) ≤ D * dt := by
  have hq : 0 < Mt / Ms := div_pos hMt hMs
  constructor
  · intro h
    have h1 : Mt / Ms ≤ exp (D * dt / tE) := by rw [div_le_iff₀' hMs]; exact h
    have h2 : log (Mt / Ms) ≤ D * dt / tE := (log_le_iff_le_exp hq).2 h1
    rw [le_div_iff₀ htE] at h2
    linarith
  · intro h
    have h2 : log (Mt / Ms) ≤ D * dt / tE := by rw [le_div_iff₀ htE]; linarith
    have h1 : Mt / Ms ≤ exp (D * dt / tE) := (log_le_iff_le_exp hq).1 h2
    rwa [div_le_iff₀' hMs] at h1

theorem qsg2_T3 (Ms D1 D2 dt1 dt2 tE : ℝ) (hMs : 0 ≤ Ms) (hD1 : 0 ≤ D1) (hD : D1 ≤ D2)
    (hdt1 : 0 ≤ dt1) (hdt : dt1 ≤ dt2) (htE : 0 < tE) :
    Ms * exp (D1 * dt1 / tE) ≤ Ms * exp (D2 * dt2 / tE) := by
  apply mul_le_mul_of_nonneg_left _ hMs
  rw [exp_le_exp]
  apply div_le_div_of_nonneg_right _ htE.le
  exact mul_le_mul hD hdt hdt1 (le_trans hD1 hD)

theorem qsg2_T4 (k mu a : ℝ) (hk : 0 ≤ k) (hmu : 0 < mu) (ha : 0 < a) :
    (0 < 1 - (k / (mu * a)) ^ 2 ↔ k < mu * a) ∧
    1 - ((mu * a) / (mu * a)) ^ 2 = 0 ∧
    (1 - (k / (mu * a)) ^ 2 < 0 ↔ mu * a < k) := by
  have hkc : 0 < mu * a := mul_pos hmu ha
  have hq0 : 0 ≤ k / (mu * a) := div_nonneg hk hkc.le
  refine ⟨?_, ?_, ?_⟩
  · rw [← div_lt_one hkc]
    constructor
    · intro h; nlinarith
    · intro h; nlinarith
  · rw [div_self hkc.ne']; norm_num
  · rw [← one_lt_div hkc]
    constructor
    · intro h; nlinarith
    · intro h; nlinarith

theorem qsg2_T5 (k1 k2 mu1 mu2 a : ℝ) (hk1 : 0 ≤ k1) (hk : k1 < k2) (hm1 : 0 < mu1)
    (hm : mu1 < mu2) (ha : 0 < a) :
    1 - (k2 / (mu1 * a)) ^ 2 < 1 - (k1 / (mu1 * a)) ^ 2 ∧
    (0 < k1 → 1 - (k1 / (mu1 * a)) ^ 2 < 1 - (k1 / (mu2 * a)) ^ 2) := by
  have hc1 : 0 < mu1 * a := mul_pos hm1 ha
  have hc2 : 0 < mu2 * a := mul_pos (by linarith) ha
  constructor
  · have h1 : k1 / (mu1 * a) < k2 / (mu1 * a) := (div_lt_div_iff_of_pos_right hc1).2 hk
    have h0 : 0 ≤ k1 / (mu1 * a) := div_nonneg hk1 hc1.le
    nlinarith
  · intro hk1p
    have hlt : mu1 * a < mu2 * a := by nlinarith
    have h1 : k1 / (mu2 * a) < k1 / (mu1 * a) := div_lt_div_of_pos_left hk1p hc1 hlt
    have h0 : 0 < k1 / (mu2 * a) := div_pos hk1p hc2
    nlinarith

theorem qsg2_T6 (k k1 k2 mu a : ℝ) (_hk : 0 ≤ k) (hmu : 0 < mu) (ha : 0 < a) (hk1 : 0 ≤ k1)
    (hk12 : k1 < k2) :
    0 < 1 / (1 + (k / (mu * a)) ^ 2) ∧ 1 / (1 + (k / (mu * a)) ^ 2) ≤ 1 ∧
    (1 / (1 + (k / (mu * a)) ^ 2) = 1 ↔ k = 0) ∧
    1 / (1 + ((mu * a) / (mu * a)) ^ 2) = 1 / 2 ∧
    1 / (1 + (k2 / (mu * a)) ^ 2) < 1 / (1 + (k1 / (mu * a)) ^ 2) := by
  have hkc : 0 < mu * a := mul_pos hmu ha
  have hpos : 0 < 1 + (k / (mu * a)) ^ 2 := by positivity
  refine ⟨by positivity, ?_, ?_, ?_, ?_⟩
  · rw [div_le_one hpos]; nlinarith [sq_nonneg (k / (mu * a))]
  · rw [div_eq_one_iff_eq hpos.ne']
    constructor
    · intro h
      have hx : (k / (mu * a)) ^ 2 = 0 := by linarith
      have hx' : k / (mu * a) = 0 := (pow_eq_zero_iff two_ne_zero).1 hx
      rcases div_eq_zero_iff.1 hx' with h' | h'
      · exact h'
      · exact absurd h' hkc.ne'
    · intro h; rw [h]; simp
  · rw [div_self hkc.ne']; norm_num
  · apply one_div_lt_one_div_of_lt (by positivity)
    have h1 : k1 / (mu * a) < k2 / (mu * a) := (div_lt_div_iff_of_pos_right hkc).2 hk12
    have h0 : 0 ≤ k1 / (mu * a) := div_nonneg hk1 hkc.le
    nlinarith

theorem qsg2_T7 (k mu1 mu2 a : ℝ) (hk : 0 < k) (hm1 : 0 < mu1) (hm : mu1 < mu2) (ha : 0 < a) :
    1 / (1 + (k / (mu1 * a)) ^ 2) < 1 / (1 + (k / (mu2 * a)) ^ 2) := by
  have hc1 : 0 < mu1 * a := mul_pos hm1 ha
  have hc2 : 0 < mu2 * a := mul_pos (by linarith) ha
  have hlt : mu1 * a < mu2 * a := by nlinarith
  have h1 : k / (mu2 * a) < k / (mu1 * a) := div_lt_div_of_pos_left hk hc1 hlt
  have h0 : 0 < k / (mu2 * a) := div_pos hk hc2
  apply one_div_lt_one_div_of_lt (by positivity)
  nlinarith

theorem qsg2_T8 (q : ℝ) : 1 - q ^ 2 ≤ 1 / (1 + q ^ 2) := by
  have hpos : 0 < 1 + q ^ 2 := by positivity
  rw [le_div_iff₀ hpos]
  nlinarith [sq_nonneg (q ^ 2)]

theorem qsg2_T9 (q : ℝ) :
    0 ≤ 1 - 1 / (1 + q ^ 2) ∧ 1 - 1 / (1 + q ^ 2) ≤ q ^ 2 ∧ |(1 - q ^ 2) - 1| = q ^ 2 := by
  have hpos : 0 < 1 + q ^ 2 := by positivity
  have hle : 1 / (1 + q ^ 2) ≤ 1 := by rw [div_le_one hpos]; nlinarith [sq_nonneg q]
  refine ⟨by linarith, ?_, ?_⟩
  · have h1 : 1 - q ^ 2 ≤ 1 / (1 + q ^ 2) := by
      rw [le_div_iff₀ hpos]; nlinarith [sq_nonneg (q ^ 2)]
    linarith
  · rw [show (1 - q ^ 2) - 1 = -(q ^ 2) by ring, abs_neg, abs_of_nonneg (sq_nonneg q)]

theorem qsg2_T10 (A M T : ℝ) (hA : 0 < A) (hM : 0 < M) (hT : 0 < T) :
    A * ((T / A) ^ ((3 : ℝ) / 2)) ^ ((2 : ℝ) / 3) = T ∧
    ((A * M ^ ((2 : ℝ) / 3)) / A) ^ ((3 : ℝ) / 2) = M := by
  have hA' : A ≠ 0 := hA.ne'
  have e1 : (3 : ℝ) / 2 * (2 / 3) = 1 := by norm_num
  have e2 : (2 : ℝ) / 3 * (3 / 2) = 1 := by norm_num
  constructor
  · rw [← rpow_mul (div_pos hT hA).le, e1, rpow_one]
    field_simp
  · rw [mul_div_cancel_left₀ _ hA', ← rpow_mul hM.le, e2, rpow_one]

theorem qsg2_T11 (T M r mu mp G kB Delta rho : ℝ) (hM : 0 < M)
    (h1 : r ^ 3 * (4 * π * Delta * rho) = 3 * M) (h2 : T * (2 * kB * r) = mu * mp * G * M) :
    3 * (2 * kB) ^ 3 * T ^ 3 = (mu * mp * G) ^ 3 * M ^ 2 * (4 * π * Delta * rho) := by
  have h3 : (T * (2 * kB * r)) ^ 3 = (mu * mp * G * M) ^ 3 := by rw [h2]
  have h4 : M * (3 * (2 * kB) ^ 3 * T ^ 3) =
      M * ((mu * mp * G) ^ 3 * M ^ 2 * (4 * π * Delta * rho)) := by
    linear_combination (-(2 * kB) ^ 3 * T ^ 3) * h1 + (4 * π * Delta * rho) * h3
  exact mul_left_cancel₀ hM.ne' h4

theorem qsg2_T12 (G M a0 cs : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (hc : 0 < cs) :
    (G * M / (G * M / cs ^ 2) ^ 2) / a0 = (sqrt (G * M / a0) / (G * M / cs ^ 2)) ^ 2 := by
  have hs : sqrt (G * M / a0) ^ 2 = G * M / a0 := sq_sqrt (by positivity)
  rw [div_pow, div_pow, hs]
  have hG' : G ≠ 0 := hG.ne'
  have hM' : M ≠ 0 := hM.ne'
  have ha' : a0 ≠ 0 := ha.ne'
  have hc' : cs ≠ 0 := hc.ne'
  field_simp

theorem qsg2_T13 (G M a0 cs : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (hc : 0 < cs) :
    (G * M / cs ^ 2 < sqrt (G * M / a0) ↔ G * M * a0 < cs ^ 4) ∧
    ((G * M / cs ^ 2) / sqrt (G * M / a0)) ^ 2 = G * M * a0 / cs ^ 4 := by
  have hGM : 0 < G * M := mul_pos hG hM
  constructor
  · rw [lt_sqrt (by positivity), div_pow, div_lt_div_iff₀ (by positivity) ha]
    constructor
    · intro h
      have h' : G * M * (G * M * a0) < G * M * cs ^ 4 := by nlinarith
      exact lt_of_mul_lt_mul_left h' hGM.le
    · intro h
      nlinarith [mul_lt_mul_of_pos_left h hGM]
  · have hs : sqrt (G * M / a0) ^ 2 = G * M / a0 := sq_sqrt (by positivity)
    rw [div_pow, hs]
    have hG' : G ≠ 0 := hG.ne'
    have hM' : M ≠ 0 := hM.ne'
    have ha' : a0 ≠ 0 := ha.ne'
    have hc' : cs ≠ 0 := hc.ne'
    field_simp

theorem qsg2_T14 (G Mb a0 s Mtot ob oc : ℝ) (hG : 0 ≤ G) (hMb : 0 ≤ Mb) (ha : 0 ≤ a0)
    (hob : 0 < ob) (hoc : 0 ≤ oc) (h : s ^ 2 = (1 / 2) * sqrt (G * Mb * a0)) :
    s ^ 4 = G * Mb * a0 / 4 ∧ Mtot / (1 + oc / ob) = Mtot * ob / (ob + oc) := by
  have hs : sqrt (G * Mb * a0) ^ 2 = G * Mb * a0 := sq_sqrt (by positivity)
  constructor
  · rw [show s ^ 4 = (s ^ 2) ^ 2 by ring, h, mul_pow, hs]
    ring
  · have hob' : ob ≠ 0 := hob.ne'
    have hsum : ob + oc ≠ 0 := by linarith
    rw [div_eq_div_iff (by positivity) hsum]
    field_simp
