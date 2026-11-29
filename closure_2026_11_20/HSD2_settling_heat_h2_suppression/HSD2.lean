/-
HSD2 algebra certificate (2026-11-20). Certifies the ALGEBRA the HSD2 lane (settling heat as a native H2 suppressor)
rests on: closed forms, identities and inequalities behind its numbers. It certifies algebra only: not physics, not any
number's source (every input number is a hypothesis or a stated rational copied from the lane's outputs), and not any
label. kappa = 1/2 FITTED; not theory closed.
  T1  settling energy per H: R (3/2) sigma^2 (m_H / X) with sigma^2 = k T / (mu m_p) is 3 R k T m_H / (2 mu m_p X)
  T2  it scales linearly with sigma^2
  T3  it is monotone in sigma^2 (R, m_H >= 0, X > 0)
  T4  E1 per H = P_1 t_set (P_1 = R e1 (m_H / X) / t_set)
  T5  window: eps_min = E_need / E_avail <= eps_max iff E_need <= eps_max E_avail (E_avail > 0)
  T6  empty window: eps_min > eps_max leaves no eps with eps_min <= eps <= eps_max
  T7  K3 exclusion as a ceiling: B < eps R (3/2) kT iff B / (R (3/2) kT) < eps
  T8  K3 fires: a ceiling below eps_min lies below every eps of the window
  T9  K3a arithmetic: R >= 5.4095, eps_min >= 0.27795 give 22 x 0.41 / (R (3/2) 4) < eps_min (22 times the ceiling)
  T10 deep well: V^2 = 2 sigma^2 gives V^2 c / D = (2c / D) sigma^2 and e_deep / ((3/2) sigma^2) = 4c / (3D)
  T11 deep-well factor at c = 4: 6.588 < 16 / (3 (ln 5 - 4/5)) < 6.590 (ln 5 bounded from Mathlib's ln 2 and series)
  T12 no-radiation unbinding: (3/2) k T (1+Y) / [R (3/2) (k T / (mu m_p)) (m_H / X)] = (1+Y) mu X m_p / (R m_H)
  T13 its arithmetic: 0.1835 < 1.0813 x 1.22 x 0.7547 x r / R < 0.1845 for r in [0.999, 1], R in [5.4095, 5.4125]
  T14 thermal-energy ratio: E_need in [18.6, 59.8] eV over (3/2) k 8000 K x 1.0813 lies in (16.6, 53.5)
  T15 inflow scaling: sqrt(l a)^3 / G = sqrt(l)^3 (sqrt(a)^3 / G) (c_s^3 / G goes as T^(3/2))
  T16 inflow monotone in T: T1 <= T2 gives sqrt(c T1)^3 / G <= sqrt(c T2)^3 / G
  T17 law dispersion: V_flat^4 = g gives (1/2) sqrt(g) = V_flat^2 / 2
  T18 E2 accounting: (3/2) max(s - s_law, 0) <= (3/2) s, and it is 0 when s_law >= s
  T19 eps_min under E2: e <= e / f for 0 < f <= 1
  T20 Eddington growth: log(M0 exp(D dt / t_E)) = log M0 + D dt / t_E
  T21 seed needed: M_t <= M0 exp(x) iff M_t exp(-x) <= M0
  T22 growth is monotone in the duty cycle (dt >= 0, t_E > 0)
  T23 duty 1/2 gives half the log gain of duty 1
  T24 t_E = t_Sal eps / (1 - eps) at eps = 1/10 is t_Sal / 9
  T25 K1 arithmetic: n_seed <= 5.983 and F <= 0.441 give 1e4 n_seed < 6.5e5 and F < 1/2
  T26 K2a: 0 <= eps <= 1 and q_max per eps <= 2.963 give eps q < 18.8
  T27 vs LCDM: r_h in [0.1, 1.12], n_settle in [0, 1.6e-6] give r_h + n / 1e-4 <= 10 and r_h + n / 1e-10 >= 0.1
  T28 vs LCDM: n_settle >= 0.015 gives r_h + n / 1e-4 > 10
  T29 FAV factor: f_b M >= 1e6 gives max(1, f_b M / 1e5) = 10 max(1, f_b M / 1e6)
  T30 FAV <= ENERGY: E / (E1 D m) <= E / E1 for D, m >= 1
  T31 K3b arithmetic: R in [5.4095, 5.4125], D in (6.588, 6.590) give 0.0205 < 4.4 / (R D 6) < 0.0206
  T32 K4: the growth factor 1 + (3/2) / (1 + z) / a_eq does not increase with z
  T33 MUTATE logic: A >= 0.278 P and eps_max <= 1 give eps_max < A / (P / 1e4) (the planted window empties)
  T34 K5: eps in both windows iff max(a1, a2) <= eps <= min(b1, b2)
  T35 radiation only raises eps_unbind: e / (P t) <= (L + e / t) / P for L >= 0
-/
import Mathlib

theorem hsd2_T1 (Rc k T mu mp mH X sig2 : ℝ) (hmu : 0 < mu) (hmp : 0 < mp) (hX : 0 < X)
    (hsig : sig2 = k * T / (mu * mp)) :
    Rc * ((3 / 2) * sig2) * (mH / X) = 3 * Rc * k * T * mH / (2 * mu * mp * X) := by
  rw [hsig]
  field_simp

theorem hsd2_T2 (Rc mH X s l : ℝ) :
    Rc * ((3 / 2) * (l * s)) * (mH / X) = l * (Rc * ((3 / 2) * s) * (mH / X)) := by
  ring

theorem hsd2_T3 (Rc mH X s1 s2 : ℝ) (hRc : 0 ≤ Rc) (hmH : 0 ≤ mH) (hX : 0 < X) (h : s1 ≤ s2) :
    Rc * ((3 / 2) * s1) * (mH / X) ≤ Rc * ((3 / 2) * s2) * (mH / X) := by
  have hq : 0 ≤ mH / X := div_nonneg hmH hX.le
  have h2 : Rc * ((3 / 2) * s1) ≤ Rc * ((3 / 2) * s2) := mul_le_mul_of_nonneg_left (by linarith) hRc
  exact mul_le_mul_of_nonneg_right h2 hq

theorem hsd2_T4 (Rc e1 mH X t : ℝ) (ht : 0 < t) :
    (Rc * e1 * (mH / X) / t) * t = Rc * e1 * (mH / X) := by
  field_simp

theorem hsd2_T5 (Eneed Eav emax : ℝ) (hE : 0 < Eav) :
    Eneed / Eav ≤ emax ↔ Eneed ≤ emax * Eav := by
  exact div_le_iff₀ hE

theorem hsd2_T6 (emin emax : ℝ) (h : emax < emin) : ¬ ∃ e : ℝ, emin ≤ e ∧ e ≤ emax := by
  rintro ⟨e, h1, h2⟩
  linarith

theorem hsd2_T7 (eps Rc kT B : ℝ) (hRc : 0 < Rc) (hkT : 0 < kT) :
    B < eps * (Rc * (3 / 2) * kT) ↔ B / (Rc * (3 / 2) * kT) < eps := by
  rw [div_lt_iff₀ (by positivity)]

theorem hsd2_T8 (emin emax ceil : ℝ) (h : ceil < emin) : ∀ e : ℝ, emin ≤ e → e ≤ emax → ceil < e := by
  intro e h1 _h2
  linarith

theorem hsd2_T9 (Rc eps : ℝ) (hR : 54095 / 10000 ≤ Rc) (he : 27795 / 100000 ≤ eps) :
    22 * ((41 / 100) / (Rc * (3 / 2) * 4)) < eps := by
  have hRp : 0 < Rc := by linarith
  have hd : 0 < Rc * (3 / 2) * 4 := by positivity
  rw [mul_div_assoc', div_lt_iff₀ hd]
  nlinarith [mul_le_mul he hR (by norm_num) (by linarith)]

theorem hsd2_T10 (V2 s c D : ℝ) (hV : V2 = 2 * s) (hs : 0 < s) (hD : 0 < D) :
    V2 * c / D = (2 * c / D) * s ∧ (V2 * c / D) / ((3 / 2) * s) = 4 * c / (3 * D) := by
  subst hV
  constructor
  · ring
  · field_simp
    ring

theorem hsd2_T11 :
    6588 / 1000 < 16 / (3 * (Real.log 5 - 4 / 5)) ∧ 16 / (3 * (Real.log 5 - 4 / 5)) < 6590 / 1000 := by
  have h2a := Real.log_two_gt_d9
  have h2b := Real.log_two_lt_d9
  have h5 : Real.log 5 = 2 * Real.log 2 + Real.log (5 / 4) := by
    calc Real.log 5 = Real.log ((2 : ℝ) ^ 2 * (5 / 4)) := by norm_num
      _ = Real.log ((2 : ℝ) ^ 2) + Real.log (5 / 4) := Real.log_mul (by norm_num) (by norm_num)
      _ = 2 * Real.log 2 + Real.log (5 / 4) := by rw [Real.log_pow]; norm_num
  have hs := Real.abs_log_sub_add_sum_range_le (x := (-1 / 4 : ℝ)) (by norm_num [abs_div]) 9
  norm_num [Finset.sum_range_succ, abs_div] at hs
  obtain ⟨hl, hu⟩ := abs_le.mp hs
  have hlo : (16094 : ℝ) / 10000 < Real.log 5 := by linarith
  have hhi : Real.log 5 < (16095 : ℝ) / 10000 := by linarith
  constructor
  · rw [lt_div_iff₀ (by linarith)]
    linarith
  · rw [div_lt_iff₀ (by linarith)]
    linarith

theorem hsd2_T12 (k T Y mu mp mH X Rc : ℝ) (hk : 0 < k) (hT : 0 < T) (hmu : 0 < mu) (hmp : 0 < mp)
    (hmH : 0 < mH) (hX : 0 < X) (hRc : 0 < Rc) :
    ((3 / 2) * k * T * (1 + Y)) / (Rc * ((3 / 2) * (k * T / (mu * mp))) * (mH / X))
      = (1 + Y) * mu * X * mp / (Rc * mH) := by
  field_simp

theorem hsd2_T13 (Rc r : ℝ) (hR1 : 54095 / 10000 ≤ Rc) (hR2 : Rc ≤ 54125 / 10000) (hr1 : 999 / 1000 ≤ r)
    (hr2 : r ≤ 1) :
    1835 / 10000 < (10813 / 10000) * (122 / 100) * (7547 / 10000) * r / Rc ∧
      (10813 / 10000) * (122 / 100) * (7547 / 10000) * r / Rc < 1845 / 10000 := by
  have hRp : 0 < Rc := by linarith
  constructor
  · rw [lt_div_iff₀ hRp]
    nlinarith
  · rw [div_lt_iff₀ hRp]
    nlinarith

theorem hsd2_T14 (kB E : ℝ) (hk1 : 8617 / 100000000 ≤ kB) (hk2 : kB ≤ 8618 / 100000000) (hE1 : 186 / 10 ≤ E)
    (hE2 : E ≤ 598 / 10) :
    166 / 10 < E / ((3 / 2) * kB * 8000 * (10813 / 10000)) ∧
      E / ((3 / 2) * kB * 8000 * (10813 / 10000)) < 535 / 10 := by
  have hd : 0 < (3 / 2) * kB * 8000 * (10813 / 10000) := by
    have : 0 < kB := by linarith
    positivity
  constructor
  · rw [lt_div_iff₀ hd]
    nlinarith
  · rw [div_lt_iff₀ hd]
    nlinarith

theorem hsd2_T15 (a l G : ℝ) (hl : 0 ≤ l) :
    Real.sqrt (l * a) ^ 3 / G = Real.sqrt l ^ 3 * (Real.sqrt a ^ 3 / G) := by
  rw [Real.sqrt_mul hl a]
  ring

theorem hsd2_T16 (c T1 T2 G : ℝ) (hc : 0 ≤ c) (hT : T1 ≤ T2) (hG : 0 < G) :
    Real.sqrt (c * T1) ^ 3 / G ≤ Real.sqrt (c * T2) ^ 3 / G := by
  apply div_le_div_of_nonneg_right _ hG.le
  apply pow_le_pow_left₀ (Real.sqrt_nonneg _)
  exact Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left hT hc)

theorem hsd2_T17 (V g : ℝ) (hV : V ^ 4 = g) : (1 / 2) * Real.sqrt g = V ^ 2 / 2 := by
  rw [← hV, show V ^ 4 = (V ^ 2) ^ 2 by ring, Real.sqrt_sq (by positivity)]
  ring

theorem hsd2_T18 (s sl : ℝ) (hs : 0 ≤ s) (hsl : 0 ≤ sl) :
    (3 / 2) * max (s - sl) 0 ≤ (3 / 2) * s ∧ (s ≤ sl → (3 / 2) * max (s - sl) 0 = 0) := by
  constructor
  · have h : max (s - sl) 0 ≤ s := max_le (by linarith) hs
    linarith
  · intro h
    rw [max_eq_right (by linarith)]
    ring

theorem hsd2_T19 (e f : ℝ) (he : 0 ≤ e) (hf0 : 0 < f) (hf1 : f ≤ 1) : e ≤ e / f := by
  rw [le_div_iff₀ hf0]
  nlinarith

theorem hsd2_T20 (M0 D dt tE : ℝ) (hM : 0 < M0) :
    Real.log (M0 * Real.exp (D * dt / tE)) = Real.log M0 + D * dt / tE := by
  rw [Real.log_mul hM.ne' (Real.exp_pos _).ne', Real.log_exp]

theorem hsd2_T21 (M0 Mt x : ℝ) : Mt ≤ M0 * Real.exp x ↔ Mt * Real.exp (-x) ≤ M0 := by
  have hpos := Real.exp_pos x
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ hpos]

theorem hsd2_T22 (M0 D1 D2 dt tE : ℝ) (hM : 0 ≤ M0) (hdt : 0 ≤ dt) (htE : 0 < tE) (hD : D1 ≤ D2) :
    M0 * Real.exp (D1 * dt / tE) ≤ M0 * Real.exp (D2 * dt / tE) := by
  apply mul_le_mul_of_nonneg_left _ hM
  apply Real.exp_le_exp.mpr
  apply div_le_div_of_nonneg_right _ htE.le
  exact mul_le_mul_of_nonneg_right hD hdt

theorem hsd2_T23 (lm0 dt tE ln10 : ℝ) :
    (lm0 + 1 * dt / tE / ln10) - lm0 = 2 * ((lm0 + (1 / 2) * dt / tE / ln10) - lm0) := by
  ring

theorem hsd2_T24 (tS : ℝ) : tS * (1 / 10) / (1 - 1 / 10) = tS / 9 := by
  ring

theorem hsd2_T25 (n F : ℝ) (hn : n ≤ 5983 / 1000) (hF : F ≤ 441 / 1000) :
    (10000 : ℝ) * n < 650000 ∧ F < 1 / 2 := by
  constructor
  · linarith
  · linarith

theorem hsd2_T26 (eps q : ℝ) (he0 : 0 ≤ eps) (he1 : eps ≤ 1) (_hq0 : 0 ≤ q) (hq : q ≤ 2963 / 1000) :
    eps * q < 188 / 10 := by
  nlinarith

theorem hsd2_T27 (rh n : ℝ) (hr0 : 1 / 10 ≤ rh) (hr : rh ≤ 112 / 100) (hn0 : 0 ≤ n) (hn : n ≤ 16 / 10000000) :
    rh + n / (1 / 10000) ≤ 10 ∧ 1 / 10 ≤ rh + n / (1 / 10000000000) := by
  have e1 : n / (1 / 10000) = 10000 * n := by ring
  have e2 : n / (1 / 10000000000) = 10000000000 * n := by ring
  rw [e1, e2]
  constructor
  · linarith
  · linarith

theorem hsd2_T28 (rh n : ℝ) (hr : 0 ≤ rh) (hn : 15 / 1000 ≤ n) : 10 < rh + n / (1 / 10000) := by
  have e1 : n / (1 / 10000) = 10000 * n := by ring
  rw [e1]
  linarith

theorem hsd2_T29 (B : ℝ) (hB : 1000000 ≤ B) : max 1 (B / 100000) = 10 * max 1 (B / 1000000) := by
  have h1 : (1 : ℝ) ≤ B / 1000000 := by rw [le_div_iff₀ (by norm_num)]; linarith
  have h2 : (1 : ℝ) ≤ B / 100000 := by rw [le_div_iff₀ (by norm_num)]; linarith
  rw [max_eq_right h1, max_eq_right h2]
  ring

theorem hsd2_T30 (E E1 Dp m : ℝ) (hE : 0 ≤ E) (hE1 : 0 < E1) (hD : 1 ≤ Dp) (hm : 1 ≤ m) :
    E / (E1 * Dp * m) ≤ E / E1 := by
  apply div_le_div_of_nonneg_left hE hE1
  have hDm : 1 ≤ Dp * m := by nlinarith
  nlinarith

theorem hsd2_T31 (Rc Dp : ℝ) (hR1 : 54095 / 10000 ≤ Rc) (hR2 : Rc ≤ 54125 / 10000) (hD1 : 6588 / 1000 < Dp)
    (hD2 : Dp < 6590 / 1000) :
    205 / 10000 < 44 / 10 / (Rc * Dp * 6) ∧ 44 / 10 / (Rc * Dp * 6) < 206 / 10000 := by
  have hRp : 0 < Rc := by linarith
  have hDp : 0 < Dp := by linarith
  have hd : 0 < Rc * Dp * 6 := by positivity
  constructor
  · rw [lt_div_iff₀ hd]
    nlinarith [mul_le_mul hR2 hD2.le hDp.le (by norm_num)]
  · rw [div_lt_iff₀ hd]
    nlinarith [mul_le_mul hR1 hD1.le (by norm_num) hRp.le]

theorem hsd2_T32 (aeq z1 z2 : ℝ) (ha : 0 < aeq) (hz1 : 0 ≤ z1) (hz : z1 ≤ z2) :
    1 + 3 / 2 / (1 + z2) / aeq ≤ 1 + 3 / 2 / (1 + z1) / aeq := by
  have h1 : 3 / 2 / (1 + z2) ≤ 3 / 2 / (1 + z1) :=
    div_le_div_of_nonneg_left (by norm_num) (by linarith) (by linarith)
  have h2 : 3 / 2 / (1 + z2) / aeq ≤ 3 / 2 / (1 + z1) / aeq := div_le_div_of_nonneg_right h1 ha.le
  linarith

theorem hsd2_T33 (A P emax : ℝ) (hP : 0 < P) (hA : 278 / 1000 * P ≤ A) (hm : emax ≤ 1) :
    emax < A / (P / 10000) := by
  rw [lt_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right hm hP.le]

theorem hsd2_T34 (a1 a2 b1 b2 e : ℝ) :
    (max a1 a2 ≤ e ∧ e ≤ min b1 b2) ↔ ((a1 ≤ e ∧ e ≤ b1) ∧ (a2 ≤ e ∧ e ≤ b2)) := by
  simp only [max_le_iff, le_min_iff]
  tauto

theorem hsd2_T35 (L e P t : ℝ) (hL : 0 ≤ L) (hP : 0 < P) (_ht : 0 < t) : e / (P * t) ≤ (L + e / t) / P := by
  rw [mul_comm P t, ← div_div]
  exact div_le_div_of_nonneg_right (by linarith) hP.le
