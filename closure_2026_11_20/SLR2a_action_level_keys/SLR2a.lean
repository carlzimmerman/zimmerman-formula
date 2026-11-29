/-
SLR2a algebra certificate (2026-11-20), lane closure_2026_11_20/SLR2a_action_level_keys (K1 and K5 screens).
Certifies algebra (closed forms, identities, inequalities the lane's numbers rest on), not physics, and no number or
label. kappa = 1/2 FITTED; not theory closed.
The clamped flat gate F3C is S(u) = exp(-max(u, 0)^3); on u > 0 it is the literal F3, exp(-u^3).
  T1   F3C: 0 < S <= 1, and S = 1 for u <= 0 (so S(0) = 1 and the gate is flat on Pi <= 0)
  T2   F3C is nonincreasing in u
  T3   derivatives of F3 (HasDerivAt): S' = -3 u^2 S and S'' = (9 u^4 - 6 u) S
  T4   the convex band: for u > 0, S'' >= 0 iff u^3 >= 2/3, and S'' < 0 iff u^3 < 2/3
  T5   1/S <= exp(u0^3) for 0 <= u <= u0 (the lane's dust-branch bound, u0 = 0.874 there)
  T6   L1 / L3: S S'' - 2 S'^2 = -S^2 (9 u^4 + 6 u) < 0 for F3 (u > 0) and -S^2 < 0 for exp(-u); P1 = 1/(1+u) gives
       S S'' - 2 S'^2 = 0; PH = (1+u)^(-1/2), written s = (1+u)^(-1/2), gives (1/4) s^6 > 0
  T7   L2: the quotient-rule form of (1/S)'' equals (2 S'^2 - S S'') / S^3
  T8   L2 at the origin (S(0) = 1): (1/S)''(0) <= 0 forces S''(0) >= 2 S'(0)^2, and S'(0) < 0 then forces S''(0) > 0
  T9   CP02 normalisation: C > 0 gives C eps^2 S'' - gamma < 0 iff (2 C eps)^2 S'' < 4 C gamma (R^2 S'' < m^2)
  T10  A_infinity: for D = C eps^2 S'' - gamma > 0, 2 C q^2 S - c^2 / D > 0 iff 2 c^2 < q^2 S (R^2 S'' - m^2),
       R = 2 C eps, m^2 = 4 C gamma
  T11  coercive line: S'' <= S''_max and 0 <= R < m / sqrt(S''_max) give R^2 S'' < m^2
  T12  FRW pole: xi >= K (1 + z_max)^3 / A gives A xi / (1 + z)^3 >= K for every 0 <= z <= z_max
  T13  H5 bound: k^2 / (mu^2 + beta k^2) <= k^2 / mu^2 for beta >= 0
  T14  w = x / (1 + x) is nondecreasing in x >= 0
  T15  X14 window: B (mu0 / mu)^2 >= b iff mu <= mu0 sqrt(B / b)
  T16  fair-share ceiling: need <= share / F_b iff F_b <= share / need
  T17  streams: N_s a0 (2 G M / c^2)^2 / G >= M iff N_s >= c^4 / (4 G M a0)
  T18  phantom mass of the law at x = r / r_M: x^2 (g - g_N) / a0 = sqrt(1/4 + x^2) - 1/2, g_N = a0 / x^2,
       g the law's positive root
  T19  offset over the threshold: (eps_bg (1 + delta) + d) / eps_bg = (1 + delta) + 2 mu^2 d / I0 at eps_bg = I0 / (2 mu^2);
       and K rho / c^2 / (I0 / 2) = rho / rho_d0 at K = 4 pi G, rho_d0 = I0 c^2 / (8 pi G)
-/
import Mathlib

open Real

theorem slr2a_T1_gate_basic (u : ℝ) :
    0 < exp (-(max u 0) ^ 3) ∧ exp (-(max u 0) ^ 3) ≤ 1 ∧ (u ≤ 0 → exp (-(max u 0) ^ 3) = 1) := by
  refine ⟨exp_pos _, ?_, ?_⟩
  · have h : 0 ≤ (max u 0) ^ 3 := pow_nonneg (le_max_right u 0) 3
    calc exp (-(max u 0) ^ 3) ≤ exp 0 := exp_le_exp.2 (by linarith)
      _ = 1 := exp_zero
  · intro hu
    rw [max_eq_right hu]
    simp

theorem slr2a_T2_gate_monotone (u v : ℝ) (h : u ≤ v) :
    exp (-(max v 0) ^ 3) ≤ exp (-(max u 0) ^ 3) := by
  apply exp_le_exp.2
  have h1 : max u 0 ≤ max v 0 := max_le_max h le_rfl
  have h0 : 0 ≤ max u 0 := le_max_right u 0
  have h3 := pow_le_pow_left₀ h0 h1 3
  linarith

theorem slr2a_T3_derivs (u : ℝ) :
    HasDerivAt (fun x => exp (-x ^ 3)) (-(3 * u ^ 2) * exp (-u ^ 3)) u
      ∧ HasDerivAt (fun x => -(3 * x ^ 2) * exp (-x ^ 3)) ((9 * u ^ 4 - 6 * u) * exp (-u ^ 3)) u := by
  have h1 : HasDerivAt (fun x => exp (-x ^ 3)) (-(3 * u ^ 2) * exp (-u ^ 3)) u := by
    refine ((hasDerivAt_pow 3 u).fun_neg.exp).congr_deriv ?_
    rw [show (3 - 1 : ℕ) = 2 from rfl]
    push_cast
    ring
  refine ⟨h1, ?_⟩
  have h2 : HasDerivAt (fun x => -(3 * x ^ 2)) (-(3 * (2 * u))) u := by
    refine (((hasDerivAt_pow 2 u).const_mul 3).fun_neg).congr_deriv ?_
    rw [show (2 - 1 : ℕ) = 1 from rfl]
    push_cast
    ring
  refine (h2.fun_mul h1).congr_deriv ?_
  ring

theorem slr2a_T4_band (u : ℝ) (hu : 0 < u) :
    (0 ≤ (9 * u ^ 4 - 6 * u) * exp (-u ^ 3) ↔ 2 / 3 ≤ u ^ 3)
      ∧ ((9 * u ^ 4 - 6 * u) * exp (-u ^ 3) < 0 ↔ u ^ 3 < 2 / 3) := by
  have he := exp_pos (-u ^ 3)
  have key : 9 * u ^ 4 - 6 * u = 9 * u * (u ^ 3 - 2 / 3) := by ring
  constructor
  · rw [mul_nonneg_iff_of_pos_right he, key]
    constructor
    · intro h
      by_contra hn
      push Not at hn
      nlinarith [mul_pos hu (sub_pos.2 hn)]
    · intro h
      nlinarith [mul_nonneg hu.le (sub_nonneg.2 h)]
  · rw [key]
    constructor
    · intro h
      by_contra hn
      push Not at hn
      nlinarith [mul_nonneg (mul_nonneg hu.le (sub_nonneg.2 hn)) he.le]
    · intro h
      have : 9 * u * (u ^ 3 - 2 / 3) < 0 := by nlinarith [mul_pos hu (sub_pos.2 h)]
      exact mul_neg_of_neg_of_pos this he

theorem slr2a_T5_inverse_bound (u u0 : ℝ) (hu : 0 ≤ u) (h : u ≤ u0) :
    1 / exp (-(max u 0) ^ 3) ≤ exp (u0 ^ 3) := by
  rw [max_eq_left hu, one_div, ← exp_neg, neg_neg]
  exact exp_le_exp.2 (pow_le_pow_left₀ hu h 3)

theorem slr2a_T6_L1_L3 (u S s t : ℝ) (hu : 0 < u) (hS : 0 < S) (hs : 0 < s) (ht : 0 < t) :
    S * ((9 * u ^ 4 - 6 * u) * S) - 2 * (-(3 * u ^ 2) * S) ^ 2 < 0
      ∧ S * S - 2 * (-S) ^ 2 < 0
      ∧ (1 / t) * (2 / t ^ 3) - 2 * (-(1 / t ^ 2)) ^ 2 = 0
      ∧ 0 < s * (3 / 4 * s ^ 5) - 2 * (-(1 / 2) * s ^ 3) ^ 2 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · have e : S * ((9 * u ^ 4 - 6 * u) * S) - 2 * (-(3 * u ^ 2) * S) ^ 2
        = -(S ^ 2 * (9 * u ^ 4 + 6 * u)) := by ring
    rw [e]
    have : 0 < S ^ 2 * (9 * u ^ 4 + 6 * u) := by positivity
    linarith
  · nlinarith [mul_pos hS hS]
  · field_simp
    ring
  · have e : s * (3 / 4 * s ^ 5) - 2 * (-(1 / 2) * s ^ 3) ^ 2 = s ^ 6 / 4 := by ring
    rw [e]
    positivity

theorem slr2a_T7_L2 (S S1 S2 : ℝ) (hS : S ≠ 0) :
    -(S2 * S ^ 2 - S1 * (2 * S * S1)) / (S ^ 2) ^ 2 = (2 * S1 ^ 2 - S * S2) / S ^ 3 := by
  field_simp
  ring

theorem slr2a_T8_L2_origin (S1 S2 : ℝ) (hconc : (2 * S1 ^ 2 - 1 * S2) / 1 ^ 3 ≤ 0) :
    2 * S1 ^ 2 ≤ S2 ∧ (S1 < 0 → 0 < S2) := by
  have h : 2 * S1 ^ 2 ≤ S2 := by
    simp only [one_pow, div_one, one_mul] at hconc
    linarith
  refine ⟨h, ?_⟩
  intro hneg
  nlinarith [mul_pos_of_neg_of_neg hneg hneg]

theorem slr2a_T9_cp02_coercive (C eps S2 gam : ℝ) (hC : 0 < C) :
    C * eps ^ 2 * S2 - gam < 0 ↔ (2 * C * eps) ^ 2 * S2 < 4 * C * gam := by
  have e : (2 * C * eps) ^ 2 * S2 = 4 * C * (C * eps ^ 2 * S2) := by ring
  rw [e]
  constructor
  · intro h
    nlinarith [mul_pos hC hC]
  · intro h
    by_contra hn
    push Not at hn
    nlinarith [mul_nonneg (by linarith : (0 : ℝ) ≤ 4 * C) hn]

theorem slr2a_T10_A_infinity (C eps S2 gam q S c : ℝ) (hD : 0 < C * eps ^ 2 * S2 - gam) :
    0 < q ^ 2 * (2 * C) * S - c ^ 2 / (C * eps ^ 2 * S2 - gam)
      ↔ 2 * c ^ 2 < q ^ 2 * S * ((2 * C * eps) ^ 2 * S2 - 4 * C * gam) := by
  have key : (2 * C * eps) ^ 2 * S2 - 4 * C * gam = 4 * C * (C * eps ^ 2 * S2 - gam) := by ring
  rw [key, sub_pos, div_lt_iff₀ hD]
  constructor <;> intro h <;> linarith

theorem slr2a_T11_coercive_line (R m S2 Smax : ℝ) (hR : 0 ≤ R) (hSm : 0 < Smax) (hS2 : S2 ≤ Smax)
    (hline : R < m / sqrt Smax) :
    R ^ 2 * S2 < m ^ 2 := by
  have hs : 0 < sqrt Smax := sqrt_pos.2 hSm
  have h1 : R * sqrt Smax < m := by rwa [lt_div_iff₀ hs] at hline
  have h0 : 0 ≤ R * sqrt Smax := mul_nonneg hR hs.le
  have h2 := mul_self_lt_mul_self h0 h1
  have h3 : R ^ 2 * Smax < m ^ 2 := by
    have e : R * sqrt Smax * (R * sqrt Smax) = R ^ 2 * (sqrt Smax ^ 2) := by ring
    rw [e, sq_sqrt hSm.le] at h2
    nlinarith
  nlinarith [mul_le_mul_of_nonneg_left hS2 (sq_nonneg R)]

theorem slr2a_T12_frw_pole (A K xi z zmax : ℝ) (hA : 0 < A) (hK : 0 < K)
    (hxi : K * (1 + zmax) ^ 3 / A ≤ xi) (hz0 : 0 ≤ z) (hz : z ≤ zmax) :
    K ≤ A * xi / (1 + z) ^ 3 := by
  have hpos : 0 < (1 + z) ^ 3 := by positivity
  rw [le_div_iff₀ hpos]
  rw [div_le_iff₀ hA] at hxi
  have hmono : (1 + z) ^ 3 ≤ (1 + zmax) ^ 3 := pow_le_pow_left₀ (by linarith) (by linarith) 3
  nlinarith [mul_le_mul_of_nonneg_left hmono hK.le]

theorem slr2a_T13_H5_bound (k mu beta : ℝ) (hmu : 0 < mu) (hb : 0 ≤ beta) :
    k ^ 2 / (mu ^ 2 + beta * k ^ 2) ≤ k ^ 2 / mu ^ 2 := by
  have h1 : 0 < mu ^ 2 := by positivity
  have h2 : 0 < mu ^ 2 + beta * k ^ 2 := by positivity
  rw [div_le_div_iff₀ h2 h1]
  nlinarith [mul_nonneg hb (sq_nonneg (k ^ 2))]

theorem slr2a_T14_w_monotone (x y : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) :
    x / (1 + x) ≤ y / (1 + y) := by
  have h1 : 0 < 1 + x := by linarith
  have h2 : 0 < 1 + y := by linarith
  rw [div_le_div_iff₀ h1 h2]
  linarith

theorem slr2a_T15_x14_window (B b mu0 mu : ℝ) (hB : 0 < B) (hb : 0 < b) (hmu0 : 0 < mu0) (hmu : 0 < mu) :
    b ≤ B * (mu0 / mu) ^ 2 ↔ mu ≤ mu0 * sqrt (B / b) := by
  have hs := sq_sqrt (div_nonneg hB.le hb.le)
  have hs0 := sqrt_nonneg (B / b)
  have hm2 : 0 < mu ^ 2 := by positivity
  rw [div_pow, mul_div_assoc', le_div_iff₀ hm2]
  constructor
  · intro h
    by_contra hn
    push Not at hn
    have h1 := mul_self_lt_mul_self (mul_nonneg hmu0.le hs0) hn
    have h2 : mu0 ^ 2 * (B / b) < mu ^ 2 := by
      have e : mu0 * sqrt (B / b) * (mu0 * sqrt (B / b)) = mu0 ^ 2 * sqrt (B / b) ^ 2 := by ring
      rw [e, hs] at h1
      nlinarith
    rw [mul_div_assoc', div_lt_iff₀ hb] at h2
    nlinarith
  · intro h
    have h1 := mul_self_le_mul_self hmu.le h
    have e : mu0 * sqrt (B / b) * (mu0 * sqrt (B / b)) = mu0 ^ 2 * sqrt (B / b) ^ 2 := by ring
    rw [e, hs, mul_div_assoc', le_div_iff₀ hb] at h1
    nlinarith

theorem slr2a_T16_fair_share (share need Fb : ℝ) (hneed : 0 < need) (hFb : 0 < Fb) :
    need ≤ share / Fb ↔ Fb ≤ share / need := by
  rw [le_div_iff₀ hFb, le_div_iff₀ hneed, mul_comm need Fb]

theorem slr2a_T17_streams (Ns a0 G M c : ℝ) (ha : 0 < a0) (hG : 0 < G) (hM : 0 < M) (hc : 0 < c) :
    M ≤ Ns * (a0 * (2 * G * M / c ^ 2) ^ 2 / G) ↔ c ^ 4 / (4 * G * M * a0) ≤ Ns := by
  have h4 : 0 < 4 * G * M * a0 := by positivity
  have hc4 : 0 < c ^ 4 := by positivity
  have e : Ns * (a0 * (2 * G * M / c ^ 2) ^ 2 / G) = Ns * (4 * G * M * a0) * M / c ^ 4 := by
    field_simp
    ring
  rw [e, le_div_iff₀ hc4, div_le_iff₀ h4]
  constructor
  · intro h
    nlinarith
  · intro h
    nlinarith

theorem slr2a_T18_phantom (a0 x : ℝ) (ha : 0 < a0) (hx : 0 < x) :
    x ^ 2 * ((a0 / x ^ 2 + sqrt ((a0 / x ^ 2) ^ 2 + 4 * (a0 / x ^ 2) * a0)) / 2 - a0 / x ^ 2) / a0
      = sqrt (1 / 4 + x ^ 2) - 1 / 2 := by
  have hx2 : 0 < x ^ 2 := by positivity
  have hin : (a0 / x ^ 2) ^ 2 + 4 * (a0 / x ^ 2) * a0 = (2 * a0 / x ^ 2) ^ 2 * (1 / 4 + x ^ 2) := by
    field_simp
    ring
  have hpos : 0 ≤ 2 * a0 / x ^ 2 := by positivity
  rw [hin, sqrt_mul (sq_nonneg _), sqrt_sq hpos]
  field_simp
  ring

theorem slr2a_T19_offsets (I0 mu delta d G c rho : ℝ) (hI : 0 < I0) (hmu : 0 < mu) (hG : 0 < G)
    (hc : 0 < c) :
    (I0 / (2 * mu ^ 2) * (1 + delta) + d) / (I0 / (2 * mu ^ 2)) = (1 + delta) + 2 * mu ^ 2 * d / I0
      ∧ 4 * π * G * rho / c ^ 2 / (I0 / 2) = rho / (I0 * c ^ 2 / (8 * π * G)) := by
  have hpi : 0 < π := pi_pos
  constructor
  · field_simp
  · field_simp
    ring
