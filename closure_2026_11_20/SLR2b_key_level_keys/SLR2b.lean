/-
SLR2b algebra certificate (2026-11-20), lane closure_2026_11_20/SLR2b_key_level_keys (key screen slr2b_screen.py).
Certifies algebra (closed forms, identities, inequalities the lane's numbers rest on), not physics, and no number or
label. kappa = 1/2 FITTED; not theory closed.
  B1   z_eq inverts the background: ((rhob0 (1 + z)^3) / rhob0)^(1/3) - 1 = z for z > -1 (so z_eq(rhob0) = 0)
  B2   the background track is monotone: rhob0 (1 + z1)^3 <= rhob0 (1 + z2)^3 iff z1 <= z2 (z > -1)
  B3   K2-N window: a self-similar settled surface f = q R_ta / R_fold meets both edges for some q > 0
       (E4 <= q k at KiDS and q f_o <= E1 at the forest) iff E4 / E1 <= k / f_o
  B4   a constant f has no window when E1 < E4; a tilt A / (1 + z) is nonincreasing in z >= 0
  B5   K2-T bound: with R_ta nondecreasing in time, f_ub(Dt) = R_ta(t - Dt) / R_fold(t) is nonincreasing in Dt, and the
       clamp at an early time t20 keeps an upper bound (R_ta(t') <= R_ta(t20) for t' <= t20)
  B6   bound logic: f <= f_ub and f_ub < E4 exclude E4 <= f (a failed necessary edge); f_ub <= E1 gives f <= E1
  B7   the cells passing all three edges form an interval in Dt: for nonincreasing f_ub's, the forest edge passing at
       d1 and the KiDS and RC100 edges passing at d2 make every d in [d1, d2] pass all three
  B8   K3 / K4 margin: 1 <= min(k / E4, E1 / f_l) iff E4 <= k and f_l <= E1
  B9   K4 threshold: delta_b >= rho_th / rhob(z) iff rho_b = delta_b rhob(z) >= rho_th
  B10  NFW shape: 1 / (x (1 + x)^2) is nonincreasing in x > 0 (a higher threshold gives a smaller settled radius)
  B11  K4 growth factor S = 1 / (1 + t^2), t = k_phys / F: 0 < S <= 1 and 0 <= 1 - S <= t^2
  B12  soft-everywhere EdS exponent: P = (3/2 f_b + sqrt(9/4 f_b^2 + 9 f_b f_c)) / 2 solves
       P^2 - (3/2) f_b P - (9/4) f_b f_c = 0, and p = (-1/2 + sqrt(1/4 + 4 P)) / 2 solves p^2 + p / 2 = P
  B13  K3 shift-charge step: log((F1 / F2)^2) = 2 log(F1 / F2)
  B14  W2 segregation: need <= share / F_b iff F_b <= share / need
  B15  beta = 2/3 model closed form: d/dx (x - arctan x) = x^2 / (1 + x^2), and r_c^2 x^2 / (1 + x^2) at x = r / r_c
       equals r^2 / (1 + (r / r_c)^2)
-/
import Mathlib

open Real

theorem slr2b_B1_zeq_inverse (r0 z : ℝ) (hr : 0 < r0) (hz : -1 < z) :
    ((r0 * (1 + z) ^ 3) / r0) ^ (1 / 3 : ℝ) - 1 = z := by
  have h1 : 0 ≤ 1 + z := by linarith
  rw [mul_div_cancel_left₀ _ hr.ne']
  rw [← rpow_natCast, ← rpow_mul h1]
  norm_num

theorem slr2b_B2_track_monotone (r0 z1 z2 : ℝ) (hr : 0 < r0) (h1 : -1 < z1) (h2 : -1 < z2) :
    r0 * (1 + z1) ^ 3 ≤ r0 * (1 + z2) ^ 3 ↔ z1 ≤ z2 := by
  have ha : 0 < 1 + z1 := by linarith
  have hb : 0 < 1 + z2 := by linarith
  constructor
  · intro h
    by_contra hn
    push Not at hn
    have hlt : (1 + z2) ^ 3 < (1 + z1) ^ 3 := by
      nlinarith [mul_pos (sub_pos.2 hn) (by positivity : 0 < (1 + z1) ^ 2 + (1 + z1) * (1 + z2) + (1 + z2) ^ 2)]
    nlinarith [mul_lt_mul_of_pos_left hlt hr]
  · intro h
    have hle : (1 + z1) ^ 3 ≤ (1 + z2) ^ 3 := pow_le_pow_left₀ ha.le (by linarith) 3
    exact mul_le_mul_of_nonneg_left hle hr.le

theorem slr2b_B3_k2n_window (k fo E1 E4 : ℝ) (hk : 0 < k) (hfo : 0 < fo) (hE1 : 0 < E1) (hE4 : 0 < E4) :
    (∃ q > 0, E4 ≤ q * k ∧ q * fo ≤ E1) ↔ E4 / E1 ≤ k / fo := by
  rw [div_le_div_iff₀ hE1 hfo]
  constructor
  · rintro ⟨q, hq, h1, h2⟩
    nlinarith [mul_le_mul_of_nonneg_right h1 hfo.le, mul_le_mul_of_nonneg_right h2 hk.le]
  · intro h
    refine ⟨E4 / k, div_pos hE4 hk, ?_, ?_⟩
    · rw [div_mul_cancel₀ _ hk.ne']
    · rw [div_mul_eq_mul_div, div_le_iff₀ hk]
      linarith

theorem slr2b_B4_constant_and_tilt (E1 E4 A z1 z2 : ℝ) (h : E1 < E4) (hA : 0 < A) (hz1 : 0 ≤ z1)
    (hz : z1 ≤ z2) :
    ¬ (∃ f : ℝ, E4 ≤ f ∧ f ≤ E1) ∧ A / (1 + z2) ≤ A / (1 + z1) := by
  constructor
  · rintro ⟨f, h1, h2⟩
    linarith
  · have h1 : 0 < 1 + z1 := by linarith
    have h2 : 0 < 1 + z2 := by linarith
    rw [div_le_div_iff₀ h2 h1]
    nlinarith

theorem slr2b_B5_k2t_bound (Rta : ℝ → ℝ) (hR : Monotone Rta) (Rf t d1 d2 t20 : ℝ) (hRf : 0 < Rf)
    (hd : d1 ≤ d2) :
    Rta (t - d2) / Rf ≤ Rta (t - d1) / Rf ∧ (∀ t', t' ≤ t20 → Rta t' ≤ Rta t20) := by
  constructor
  · rw [div_le_div_iff_of_pos_right hRf]
    exact hR (by linarith)
  · intro t' ht
    exact hR ht

theorem slr2b_B6_bound_logic (f fub E1 E4 : ℝ) (hf : f ≤ fub) :
    (fub < E4 → ¬ (E4 ≤ f)) ∧ (fub ≤ E1 → f ≤ E1) := by
  constructor
  · intro h1 h2
    linarith
  · intro h1
    linarith

theorem slr2b_B7_interval (g9 g8 gF : ℝ → ℝ) (h9 : Antitone g9) (h8 : Antitone g8) (hF : Antitone gF)
    (E1 E4 L8 d1 d2 d : ℝ) (hd1 : d1 ≤ d) (hd2 : d ≤ d2) (hF1 : gF d1 ≤ E1) (h92 : E4 ≤ g9 d2)
    (h82 : L8 ≤ g8 d2) :
    gF d ≤ E1 ∧ E4 ≤ g9 d ∧ L8 ≤ g8 d :=
  ⟨le_trans (hF hd1) hF1, le_trans h92 (h9 hd2), le_trans h82 (h8 hd2)⟩

theorem slr2b_B8_margin (k fl E1 E4 : ℝ) (hE4 : 0 < E4) (hfl : 0 < fl) :
    1 ≤ min (k / E4) (E1 / fl) ↔ E4 ≤ k ∧ fl ≤ E1 := by
  rw [le_min_iff, one_le_div hE4, one_le_div hfl]

theorem slr2b_B9_k4_threshold (d rth rb : ℝ) (hr : 0 < rb) :
    rth / rb ≤ d ↔ rth ≤ d * rb := by
  rw [div_le_iff₀ hr]

theorem slr2b_B10_nfw_shape (x y : ℝ) (hx : 0 < x) (hxy : x ≤ y) :
    1 / (y * (1 + y) ^ 2) ≤ 1 / (x * (1 + x) ^ 2) := by
  have hy : 0 < y := lt_of_lt_of_le hx hxy
  have h1 : (1 + x) ^ 2 ≤ (1 + y) ^ 2 := pow_le_pow_left₀ (by linarith) (by linarith) 2
  apply one_div_le_one_div_of_le (by positivity)
  exact mul_le_mul hxy h1 (by positivity) hy.le

theorem slr2b_B11_growth_factor (t : ℝ) :
    0 < 1 / (1 + t ^ 2) ∧ 1 / (1 + t ^ 2) ≤ 1 ∧ 0 ≤ 1 - 1 / (1 + t ^ 2) ∧ 1 - 1 / (1 + t ^ 2) ≤ t ^ 2 := by
  have hpos : 0 < 1 + t ^ 2 := by positivity
  have hle : 1 / (1 + t ^ 2) ≤ 1 := by
    rw [div_le_one hpos]
    nlinarith [sq_nonneg t]
  refine ⟨by positivity, hle, by linarith, ?_⟩
  have e : 1 - 1 / (1 + t ^ 2) = t ^ 2 / (1 + t ^ 2) := by
    field_simp
    ring
  rw [e, div_le_iff₀ hpos]
  nlinarith [sq_nonneg t, mul_nonneg (sq_nonneg t) (sq_nonneg t)]

theorem slr2b_B12_eds_exponent (fb fc : ℝ) (hb : 0 ≤ fb) (hc : 0 ≤ fc) :
    let P := (3 / 2 * fb + sqrt (9 / 4 * fb ^ 2 + 9 * fb * fc)) / 2
    let p := (-1 / 2 + sqrt (1 / 4 + 4 * P)) / 2
    P ^ 2 - 3 / 2 * fb * P - 9 / 4 * fb * fc = 0 ∧ p ^ 2 + p / 2 = P := by
  intro P p
  have h0 : 0 ≤ 9 / 4 * fb ^ 2 + 9 * fb * fc := by positivity
  have hs := sq_sqrt h0
  have hP : 0 ≤ P := by
    simp only [P]
    positivity
  have h1 : 0 ≤ 1 / 4 + 4 * P := by linarith
  have hs2 := sq_sqrt h1
  constructor
  · simp only [P]
    linear_combination (1 / 4) * hs
  · simp only [p]
    linear_combination (1 / 4) * hs2

theorem slr2b_B13_log_step (F1 F2 : ℝ) :
    log ((F1 / F2) ^ 2) = 2 * log (F1 / F2) := by
  rw [log_pow]
  push_cast
  ring

theorem slr2b_B14_segregation (share need Fb : ℝ) (hneed : 0 < need) (hFb : 0 < Fb) :
    need ≤ share / Fb ↔ Fb ≤ share / need := by
  rw [le_div_iff₀ hFb, le_div_iff₀ hneed, mul_comm need Fb]

theorem slr2b_B15_beta_model (x r rc : ℝ) (hrc : 0 < rc) :
    HasDerivAt (fun y => y - arctan y) (x ^ 2 / (1 + x ^ 2)) x
      ∧ rc ^ 2 * ((r / rc) ^ 2 / (1 + (r / rc) ^ 2)) = r ^ 2 / (1 + (r / rc) ^ 2) := by
  constructor
  · refine ((hasDerivAt_id' x).sub (hasDerivAt_arctan x)).congr_deriv ?_
    have hpos : 0 < 1 + x ^ 2 := by positivity
    field_simp
    ring
  · field_simp
