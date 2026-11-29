/-
GCR1 algebra certificate (2026-11-20). Lane: closure_2026_11_20/GCR1_gated_collapse_run. NOT ADOPTED candidate.
This certificate certifies ALGEBRA (closed forms, identities, inequalities the lane's numbers rest on), not physics,
and no number or label. It does not certify the collapse runs, the CP02 health test's coefficients, or any frozen xi.
kappa = 1/2 FITTED; not theory closed.

  G1  the F3C gate S(u) = exp(-max(u,0)^3): S = 1 for u <= 0, S = exp(-u^3) for u >= 0, and 0 < S <= 1
  G2  S'(u) = -3 u^2 exp(-u^3), S''(u) = (9 u^4 - 6 u) exp(-u^3) on the u >= 0 branch, and S'(0) = 0
  G3  band edge: for u > 0, S''(u) > 0  <=>  u^3 > 2/3   (U_BAND_LO = (2/3)^(1/3))
  G4  dust branch: u^3 <= 2/3  =>  1 / S <= exp(2/3), and exp(2/3) < 2
  G5  charge split on scale L (k = 1/L): dust N mu^2 S/(mu^2 S + k^2) + polarization N k^2/(mu^2 S + k^2) = N,
      and the polarization equals N / (1 + mu^2 S L^2)
  G6  Pi ~ N / (mu L)^2: N / (1 + mu^2 S L^2) <= N / (mu^2 S L^2), and it strictly decreases as L grows
  G7  coercive line: R^2 s <= m^2  <=>  R <= m / sqrt s; and R <= m / sqrt(smax), 0 < s <= smax  =>  R^2 s <= m^2
  G8  the code's log form of non-coercion: 2 log m < 2 log R + log s  <=>  m^2 < R^2 s
  G9  R x xi comparison: R xi = P >= P0 > 0 and 0 < xi <= xi_max  =>  R >= P0 / xi_max;
      if also m / sqrt s < P0 / xi_max then m^2 < R^2 s (non-coercive at every xi up to xi_max)
  G10 Yukawa fold charge (C, a constant, taken out of the integral): (mu/2) C int_0^inf s^(-1/2) exp(-mu s) ds
      = (sqrt pi / 2) C sqrt mu   (Gamma(1/2) = sqrt pi)
  G11 fold density: d = a delta^2 / 2 (a, delta > 0)  =>  a delta = sqrt(2 a d), and the two-stream density
      2 rho X^2 / (r^2 a delta) = [2 rho X^2 / (r^2 sqrt(2 a))] / sqrt d   (n = C d^(-1/2))
  G12 fold vertex: A X^2 + B X + C = A (X - (-B / (2A)))^2 + (C - B^2 / (4A))   (A != 0)
  G13 the code's log difference: max(a,b) + log(1 - exp(-|a - b|)) = log|exp a - exp b|   (a != b)
  G14 S1-2 / S1-3: R_J = (1 + delta)/xi  =>  R_J xi eps_bg = (1 + delta) eps_bg; R_J <= Lc  <=>  delta <= Lc xi - 1;
      n / (xi rho) <= Lc  <=>  n <= Lc xi rho
  G15 delivery bookkeeping: M_b,obs = (1 - f) M_b  =>  Y_obs = (M_c / M_b) / (1 - f), strictly increasing in f;
      r_M,obs = sqrt(1 - f) r_M
  G16 the coarse Laplacian in ln r: with n(r) = g(ln r), n'(r) = g1(ln r) / r, so r^2 n' = r g1(ln r), and
      d/dr [r g1(ln r)] = g1(ln r) + g2 (g2 = g1'(ln r)); hence lap n = (n_s + n_ss) / r^2
-/
import Mathlib

open Real

theorem gcr1_G1 (u : ℝ) :
    (u ≤ 0 → exp (-((max u 0) ^ 3)) = 1) ∧ (0 ≤ u → exp (-((max u 0) ^ 3)) = exp (-(u ^ 3))) ∧
      0 < exp (-((max u 0) ^ 3)) ∧ exp (-((max u 0) ^ 3)) ≤ 1 := by
  refine ⟨fun h => ?_, fun h => ?_, exp_pos _, ?_⟩
  · rw [max_eq_right h]
    simp
  · rw [max_eq_left h]
  · rw [exp_le_one_iff]
    have h0 : 0 ≤ max u 0 := le_max_right u 0
    have h3 : 0 ≤ (max u 0) ^ 3 := pow_nonneg h0 3
    linarith

theorem gcr1_G2 (u : ℝ) :
    HasDerivAt (fun v : ℝ => exp (-(v ^ 3))) (-3 * u ^ 2 * exp (-(u ^ 3))) u ∧
      HasDerivAt (fun v : ℝ => -3 * v ^ 2 * exp (-(v ^ 3))) ((9 * u ^ 4 - 6 * u) * exp (-(u ^ 3))) u ∧
      -3 * (0 : ℝ) ^ 2 * exp (-((0 : ℝ) ^ 3)) = 0 := by
  have hp : HasDerivAt (fun v : ℝ => -(v ^ 3)) (-((3 : ℕ) * u ^ (3 - 1))) u := (hasDerivAt_pow 3 u).neg
  have h1 : HasDerivAt (fun v : ℝ => exp (-(v ^ 3))) (-3 * u ^ 2 * exp (-(u ^ 3))) u := by
    refine hp.exp.congr_deriv ?_
    rw [show (3 : ℕ) - 1 = 2 from rfl]
    push_cast
    ring
  have hq : HasDerivAt (fun v : ℝ => -3 * v ^ 2) (-3 * ((2 : ℕ) * u ^ (2 - 1))) u :=
    (hasDerivAt_pow 2 u).const_mul (-3)
  refine ⟨h1, (hq.mul h1).congr_deriv ?_, by norm_num⟩
  rw [show (2 : ℕ) - 1 = 1 from rfl]
  push_cast
  ring

theorem gcr1_G3 (u : ℝ) (hu : 0 < u) :
    0 < (9 * u ^ 4 - 6 * u) * exp (-(u ^ 3)) ↔ 2 / 3 < u ^ 3 := by
  rw [mul_pos_iff_of_pos_right (exp_pos _)]
  constructor
  · intro h
    by_contra hc
    rw [not_lt] at hc
    nlinarith [mul_nonneg hu.le (sub_nonneg.mpr hc)]
  · intro h
    nlinarith [mul_pos hu (sub_pos.mpr h)]

theorem gcr1_G4 (u : ℝ) (h : u ^ 3 ≤ 2 / 3) :
    1 / exp (-(u ^ 3)) ≤ exp (2 / 3) ∧ exp (2 / 3 : ℝ) < 2 := by
  constructor
  · rw [one_div, ← exp_neg, neg_neg]
    exact exp_le_exp.mpr h
  · have h1 : exp (2 / 3 : ℝ) ^ 3 = exp 2 := by
      rw [← exp_nat_mul]
      norm_num
    have h2 : exp (2 : ℝ) < 8 := by
      have he := exp_one_lt_d9
      have h3 : exp (2 : ℝ) = exp 1 ^ 2 := by
        rw [← exp_nat_mul]
        norm_num
      rw [h3]
      nlinarith [exp_pos 1]
    by_contra hc
    rw [not_lt] at hc
    have h4 : (2 : ℝ) ^ 3 ≤ exp (2 / 3 : ℝ) ^ 3 := pow_le_pow_left₀ (by norm_num) hc 3
    norm_num at h4
    linarith

theorem gcr1_G5 (N mu S L : ℝ) (hmu : 0 < mu) (hS : 0 < S) (hL : 0 < L) :
    N * mu ^ 2 * S / (mu ^ 2 * S + (1 / L) ^ 2) + N * (1 / L) ^ 2 / (mu ^ 2 * S + (1 / L) ^ 2) = N ∧
      N * (1 / L) ^ 2 / (mu ^ 2 * S + (1 / L) ^ 2) = N / (1 + mu ^ 2 * S * L ^ 2) := by
  have ha : 0 < mu ^ 2 * S := mul_pos (pow_pos hmu 2) hS
  have hD : 0 < mu ^ 2 * S + (1 / L) ^ 2 := add_pos_of_pos_of_nonneg ha (sq_nonneg _)
  have hE : 0 < 1 + mu ^ 2 * S * L ^ 2 := by
    have := mul_pos ha (pow_pos hL 2)
    linarith
  have hLL : (1 / L) ^ 2 * L ^ 2 = 1 := by
    rw [← mul_pow, one_div, inv_mul_cancel₀ hL.ne', one_pow]
  constructor
  · rw [← add_div, div_eq_iff hD.ne']
    ring
  · rw [div_eq_div_iff hD.ne' hE.ne']
    linear_combination (N * mu ^ 2 * S) * hLL

theorem gcr1_G6 (N mu S L L1 L2 : ℝ) (hN : 0 < N) (hmu : 0 < mu) (hS : 0 < S) (hL : 0 < L)
    (h1 : 0 < L1) (h12 : L1 < L2) :
    N / (1 + mu ^ 2 * S * L ^ 2) ≤ N / (mu ^ 2 * S * L ^ 2) ∧
      N / (1 + mu ^ 2 * S * L2 ^ 2) < N / (1 + mu ^ 2 * S * L1 ^ 2) := by
  have ha : 0 < mu ^ 2 * S := mul_pos (pow_pos hmu 2) hS
  constructor
  · have hx : 0 < mu ^ 2 * S * L ^ 2 := mul_pos ha (pow_pos hL 2)
    exact div_le_div_of_nonneg_left hN.le hx (by linarith)
  · have hx1 : 0 < mu ^ 2 * S * L1 ^ 2 := mul_pos ha (pow_pos h1 2)
    have hsq : L1 ^ 2 < L2 ^ 2 := by nlinarith
    have hlt : mu ^ 2 * S * L1 ^ 2 < mu ^ 2 * S * L2 ^ 2 := mul_lt_mul_of_pos_left hsq ha
    exact div_lt_div_of_pos_left hN (by linarith) (by linarith)

theorem gcr1_G7 (R m s smax : ℝ) (hR : 0 ≤ R) (hm : 0 ≤ m) (hs : 0 < s) (hss : s ≤ smax) :
    (R ^ 2 * s ≤ m ^ 2 ↔ R ≤ m / sqrt s) ∧ (R ≤ m / sqrt smax → R ^ 2 * s ≤ m ^ 2) := by
  have hq : 0 < sqrt s := sqrt_pos.mpr hs
  have hq2 : sqrt s * sqrt s = s := mul_self_sqrt hs.le
  have hsmax : 0 < smax := lt_of_lt_of_le hs hss
  have hQ : 0 < sqrt smax := sqrt_pos.mpr hsmax
  have hQ2 : sqrt smax * sqrt smax = smax := mul_self_sqrt hsmax.le
  have hRq : 0 ≤ R * sqrt s := mul_nonneg hR hq.le
  constructor
  · rw [le_div_iff₀ hq]
    have e : R ^ 2 * s = (R * sqrt s) * (R * sqrt s) := by
      linear_combination (-R ^ 2) * hq2
    rw [e]
    constructor
    · intro h
      by_contra hc
      rw [not_le] at hc
      have := mul_self_lt_mul_self hm hc
      linarith
    · intro h
      have := mul_self_le_mul_self hRq h
      nlinarith
  · intro h
    rw [le_div_iff₀ hQ] at h
    have h3 := mul_self_le_mul_self (mul_nonneg hR hQ.le) h
    have e : R * sqrt smax * (R * sqrt smax) = R ^ 2 * smax := by
      linear_combination R ^ 2 * hQ2
    rw [e] at h3
    have h4 : R ^ 2 * s ≤ R ^ 2 * smax := mul_le_mul_of_nonneg_left hss (sq_nonneg R)
    nlinarith

theorem gcr1_G8 (R s m : ℝ) (hR : 0 < R) (hs : 0 < s) (hm : 0 < m) :
    2 * log m < 2 * log R + log s ↔ m ^ 2 < R ^ 2 * s := by
  have e1 : log (m ^ 2) = 2 * log m := by
    rw [log_pow]
    norm_num
  have e2 : log (R ^ 2 * s) = 2 * log R + log s := by
    rw [log_mul (pow_pos hR 2).ne' hs.ne', log_pow]
    norm_num
  rw [← e1, ← e2]
  exact log_lt_log_iff (pow_pos hm 2) (mul_pos (pow_pos hR 2) hs)

theorem gcr1_G9 (P P0 xi xmax R m s : ℝ) (hP0 : 0 < P0) (hP : P0 ≤ P) (hxi : 0 < xi) (hxx : xi ≤ xmax)
    (hR : R * xi = P) (hm : 0 ≤ m) (hs : 0 < s) :
    P0 / xmax ≤ R ∧ (m / sqrt s < P0 / xmax → m ^ 2 < R ^ 2 * s) := by
  have hxmax : 0 < xmax := lt_of_lt_of_le hxi hxx
  have hRpos : 0 < R := by nlinarith
  have h1 : P0 / xmax ≤ R := by
    rw [div_le_iff₀ hxmax]
    have := mul_le_mul_of_nonneg_left hxx hRpos.le
    linarith
  refine ⟨h1, fun h => ?_⟩
  have hq : 0 < sqrt s := sqrt_pos.mpr hs
  have h2 : m / sqrt s < R := lt_of_lt_of_le h h1
  rw [div_lt_iff₀ hq] at h2
  have h3 : m * m < (R * sqrt s) * (R * sqrt s) := mul_self_lt_mul_self hm h2
  have e : (R * sqrt s) * (R * sqrt s) = R ^ 2 * s := by
    linear_combination R ^ 2 * mul_self_sqrt hs.le
  rw [e] at h3
  nlinarith

theorem gcr1_G10 (mu C : ℝ) (hmu : 0 < mu) :
    (mu / 2) * (C * ∫ s in Set.Ioi (0 : ℝ), s ^ (-(1 / 2 : ℝ)) * exp (-(mu * s)))
      = (sqrt π / 2) * C * sqrt mu := by
  have key := integral_rpow_mul_exp_neg_mul_Ioi (a := (1 / 2 : ℝ)) (by norm_num) hmu
  rw [show (1 / 2 : ℝ) - 1 = -(1 / 2) by norm_num, Gamma_one_half_eq] at key
  rw [key]
  have h1 : (1 / mu) ^ (1 / 2 : ℝ) * sqrt mu = 1 := by
    rw [← sqrt_eq_rpow, ← sqrt_mul (by positivity : (0 : ℝ) ≤ 1 / mu), one_div, inv_mul_cancel₀ hmu.ne',
      sqrt_one]
  have h2 : mu = sqrt mu * sqrt mu := (mul_self_sqrt hmu.le).symm
  linear_combination (C * (1 / mu) ^ (1 / 2 : ℝ) * sqrt π / 2) * h2 + (C * sqrt π * sqrt mu / 2) * h1

theorem gcr1_G11 (rho X r a δ d : ℝ) (ha : 0 < a) (hδ : 0 < δ) (hd : d = a * δ ^ 2 / 2) :
    a * δ = sqrt (2 * a * d) ∧
      2 * rho * X ^ 2 / (r ^ 2 * (a * δ)) = (2 * rho * X ^ 2 / (r ^ 2 * sqrt (2 * a))) / sqrt d := by
  have e1 : 2 * a * d = (a * δ) ^ 2 := by
    rw [hd]
    ring
  have h1 : a * δ = sqrt (2 * a * d) := by
    rw [e1, sqrt_sq (mul_pos ha hδ).le]
  refine ⟨h1, ?_⟩
  have e2 : sqrt (2 * a) * sqrt d = a * δ := by
    rw [← sqrt_mul (by positivity : (0 : ℝ) ≤ 2 * a), ← h1]
  rw [div_div, show r ^ 2 * sqrt (2 * a) * sqrt d = r ^ 2 * (a * δ) by rw [mul_assoc, e2]]

theorem gcr1_G12 (A B C X : ℝ) (hA : A ≠ 0) :
    A * X ^ 2 + B * X + C = A * (X - (-B / (2 * A))) ^ 2 + (C - B ^ 2 / (4 * A)) := by
  have hu : A * A⁻¹ = 1 := mul_inv_cancel₀ hA
  linear_combination (-(X * B + B ^ 2 * A⁻¹ / 4)) * hu

theorem gcr1_G13 (a b : ℝ) (hab : a ≠ b) :
    max a b + log (1 - exp (-|a - b|)) = log |exp a - exp b| := by
  rcases lt_or_gt_of_ne hab with h | h
  · have h1 : 0 < 1 - exp (a - b) := by
      have := exp_lt_one_iff.mpr (sub_neg.mpr h)
      linarith
    have e : exp b * (1 - exp (a - b)) = -(exp a - exp b) := by
      rw [mul_sub, mul_one, ← exp_add, show b + (a - b) = a by ring]
      ring
    rw [max_eq_right h.le, abs_of_neg (sub_neg.mpr h), abs_of_neg (sub_neg.mpr (exp_lt_exp.mpr h)), neg_neg,
      ← e, log_mul (exp_pos b).ne' h1.ne', log_exp]
  · have h1 : 0 < 1 - exp (b - a) := by
      have := exp_lt_one_iff.mpr (sub_neg.mpr h)
      linarith
    have e : exp a * (1 - exp (b - a)) = exp a - exp b := by
      rw [mul_sub, mul_one, ← exp_add, show a + (b - a) = b by ring]
    rw [max_eq_left h.le, abs_of_pos (sub_pos.mpr h), abs_of_pos (sub_pos.mpr (exp_lt_exp.mpr h)), neg_sub,
      ← e, log_mul (exp_pos a).ne' h1.ne', log_exp]

theorem gcr1_G14 (δ xi eps_bg Lc n rho RJ : ℝ) (hxi : 0 < xi) (hrho : 0 < rho) (hRJ : RJ = (1 + δ) / xi) :
    RJ * xi * eps_bg = (1 + δ) * eps_bg ∧ (RJ ≤ Lc ↔ δ ≤ Lc * xi - 1) ∧
      (n / (xi * rho) ≤ Lc ↔ n ≤ Lc * xi * rho) := by
  refine ⟨?_, ?_, ?_⟩
  · rw [hRJ, div_mul_cancel₀ (1 + δ) hxi.ne']
  · rw [hRJ, div_le_iff₀ hxi]
    constructor <;> intro h <;> linarith
  · rw [div_le_iff₀ (mul_pos hxi hrho)]
    constructor <;> intro h <;> linarith

theorem gcr1_G15 (Mc Mb f1 f2 G a0 : ℝ) (hMc : 0 < Mc) (hMb : 0 < Mb) (h12 : f1 < f2) (hf2 : f2 < 1) :
    Mc / ((1 - f1) * Mb) = (Mc / Mb) / (1 - f1) ∧ Mc / ((1 - f1) * Mb) < Mc / ((1 - f2) * Mb) ∧
      sqrt (G * ((1 - f1) * Mb) / a0) = sqrt (1 - f1) * sqrt (G * Mb / a0) := by
  refine ⟨?_, ?_, ?_⟩
  · rw [div_div, mul_comm Mb (1 - f1)]
  · have hpos : 0 < (1 - f2) * Mb := mul_pos (by linarith) hMb
    have hlt : (1 - f2) * Mb < (1 - f1) * Mb := mul_lt_mul_of_pos_right (by linarith) hMb
    exact div_lt_div_of_pos_left hMc hpos hlt
  · rw [show G * ((1 - f1) * Mb) / a0 = (1 - f1) * (G * Mb / a0) by ring, sqrt_mul (by linarith)]

theorem gcr1_G16 (g1 : ℝ → ℝ) (g2 r : ℝ) (hr : 0 < r) (hg : HasDerivAt g1 g2 (log r)) :
    HasDerivAt (fun x : ℝ => x * g1 (log x)) (g1 (log r) + g2) r ∧ r ^ 2 * (g1 (log r) / r) = r * g1 (log r) := by
  have hu : r * r⁻¹ = 1 := mul_inv_cancel₀ hr.ne'
  have hl : HasDerivAt log r⁻¹ r := hasDerivAt_log hr.ne'
  have hc : HasDerivAt (fun x : ℝ => g1 (log x)) (g2 * r⁻¹) r := hg.comp r hl
  have hm : HasDerivAt (fun x : ℝ => x * g1 (log x)) (1 * g1 (log r) + r * (g2 * r⁻¹)) r :=
    (hasDerivAt_id' (x := r)).mul hc
  constructor
  · refine hm.congr_deriv ?_
    linear_combination g2 * hu
  · rw [div_eq_mul_inv]
    linear_combination (r * g1 (log r)) * hu
