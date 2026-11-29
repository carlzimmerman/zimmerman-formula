/-
AMW1 algebra certificate (2026-11-20). Lane: closure_2026_11_20/AMW1_amount_wall_same_rules.
This certificate certifies ALGEBRA (closed forms, identities, inequalities the lane's numbers rest on), not physics,
and no number or label. A9's decimals certify only the order of the two quoted decimals (1.727 < 5.41), not that
either value is right.
kappa = 1/2 FITTED; not theory closed.

  A1  the shared identity: B = Fb Bi, C = Fc R Bi  =>  C / B = R Fc / Fb   (Mc / Mb = R Fc / Fb)
  A2  with Fc = 1 and Y Fb = R Fc: F_out = 1 - Fb = 1 - R / Y
  A3  F_out = 1 - R / Y strictly increases with Y (a larger Y needs a larger F_out) and strictly decreases with R
  A4  error propagation of F_out: d/dY (1 - R / Y) = R / Y^2
  A5  census quantity: Q = f Y / R = f / (1 - F_out); Q <= L  <=>  Y <= L R / f  <=>  f / L <= R / Y (= Fb)
  A6  same rules both sides: Q increases with Y, so Y_B <= Y_L and Q_L <= L give Q_B <= L
  A7  no pairing with Y_B <= Y_L has Q_L <= L < Q_B (the census cannot allow LCDM's need and refuse form B's)
  A8  the ALLOWED line L = 1 - (f_icm + f_groups): Q <= L  <=>  Q + f_icm + f_groups <= 1;
      lost baryons Q - f = f (Y - R) / R
  A9  delivery: Y_del,max = q / (f / L); SHORT (Y_del,max < Y)  <=>  L < Q_A = f Y / q
  A10 delivery comparison: q < R  =>  q / Fb < R / Fb for every Fb > 0; 1.727 < 5.41 and 3 < 5.41 / 1.727
  A11 inverse of X(x) = (sqrt(1 + 4 x^2) - 1) / 2: X(x) = R  <=>  x^2 = R (1 + R)   (x_b^2 = R (1 + R), R >= 0)
  A12 GAS1 column: with r^2 a0 = x^2 G Mb and the L1 need Mb (x^2 / xb^2 - 1),
      (Mb + need) / (pi r^2) = a0 / (pi G xb^2)
  A13 L3 need per baryon: (1 + Y) / (1 + R) - 1 = (Y - R) / (1 + R)
-/
import Mathlib

open Real

theorem amw1_A1 (Bi Fb Fc R : ℝ) (hBi : 0 < Bi) (hFb : 0 < Fb) :
    (Fc * R * Bi) / (Fb * Bi) = R * Fc / Fb := by
  rw [div_eq_div_iff (mul_pos hFb hBi).ne' hFb.ne']
  ring

theorem amw1_A2 (R Fb Fc Y : ℝ) (hR : 0 < R) (hFb : 0 < Fb) (hFc : Fc = 1) (hY : Y * Fb = R * Fc) :
    1 - Fb = 1 - R / Y := by
  subst hFc
  have hYpos : 0 < Y := by nlinarith
  have h : R / Y = Fb := by
    rw [div_eq_iff hYpos.ne']
    linear_combination -hY
  rw [h]

theorem amw1_A3 (R R' Y Y1 Y2 : ℝ) (hR : 0 < R) (h1 : 0 < Y1) (h12 : Y1 < Y2) (hY : 0 < Y) (hRR : R < R') :
    1 - R / Y1 < 1 - R / Y2 ∧ 1 - R' / Y < 1 - R / Y := by
  constructor
  · have : R / Y2 < R / Y1 := div_lt_div_of_pos_left hR h1 h12
    linarith
  · have : R / Y < R' / Y := div_lt_div_of_pos_right hRR hY
    linarith

theorem amw1_A4 (R Y : ℝ) (hY : Y ≠ 0) :
    HasDerivAt (fun y : ℝ => 1 - R / y) (R / Y ^ 2) Y := by
  have h1 : HasDerivAt (fun y : ℝ => R * y⁻¹) (R * -(Y ^ 2)⁻¹) Y := (hasDerivAt_inv hY).const_mul R
  have h2 : HasDerivAt (fun y : ℝ => 1 - R * y⁻¹) (0 - R * -(Y ^ 2)⁻¹) Y :=
    (hasDerivAt_const Y (1 : ℝ)).sub h1
  have e : (fun y : ℝ => 1 - R / y) = fun y => 1 - R * y⁻¹ := by
    funext y
    rw [div_eq_mul_inv]
  rw [e]
  exact h2.congr_deriv (by ring)

theorem amw1_A5 (f R Y L : ℝ) (hf : 0 < f) (hR : 0 < R) (hY : 0 < Y) (hL : 0 < L) :
    f * Y / R = f / (1 - (1 - R / Y)) ∧ (f * Y / R ≤ L ↔ Y ≤ L * R / f) ∧
      (f * Y / R ≤ L ↔ f / L ≤ R / Y) := by
  refine ⟨?_, ?_, ?_⟩
  · have e : 1 - (1 - R / Y) = R / Y := by ring
    rw [e, div_div_eq_mul_div]
  · rw [div_le_iff₀ hR, le_div_iff₀ hf]
    constructor <;> intro h <;> linarith
  · rw [div_le_iff₀ hR, div_le_div_iff₀ hL hY]
    constructor <;> intro h <;> linarith

theorem amw1_A6 (f R YB YL L : ℝ) (hf : 0 ≤ f) (hR : 0 < R) (hBL : YB ≤ YL) (hL : f * YL / R ≤ L) :
    f * YB / R ≤ L := by
  rw [div_le_iff₀ hR] at hL ⊢
  have := mul_le_mul_of_nonneg_left hBL hf
  linarith

theorem amw1_A7 (f R YB YL L : ℝ) (hf : 0 ≤ f) (hR : 0 < R) (hBL : YB ≤ YL) :
    ¬ (f * YL / R ≤ L ∧ L < f * YB / R) := by
  rintro ⟨h1, h2⟩
  rw [div_le_iff₀ hR] at h1
  rw [lt_div_iff₀ hR] at h2
  have := mul_le_mul_of_nonneg_left hBL hf
  linarith

theorem amw1_A8 (Q f Y R ficm fgr : ℝ) (hR : 0 < R) (hQ : Q = f * Y / R) :
    (Q ≤ 1 - (ficm + fgr) ↔ Q + ficm + fgr ≤ 1) ∧ Q - f = f * (Y - R) / R := by
  constructor
  · constructor <;> intro h <;> linarith
  · rw [hQ]
    have h1 : f * R / R = f := by rw [mul_div_assoc, div_self hR.ne', mul_one]
    have h2 : f * (Y - R) / R = f * Y / R - f * R / R := by ring
    rw [h2, h1]

theorem amw1_A9 (q f L Y : ℝ) (hq : 0 < q) (hf : 0 < f) (_hL : 0 < L) :
    q / (f / L) < Y ↔ L < f * Y / q := by
  rw [div_div_eq_mul_div, div_lt_iff₀ hf, lt_div_iff₀ hq]
  constructor <;> intro h <;> linarith

theorem amw1_A10 (q R Fb : ℝ) (hFb : 0 < Fb) (hqR : q < R) :
    q / Fb < R / Fb ∧ (1.727 : ℝ) < 5.41 ∧ (3 : ℝ) < 5.41 / 1.727 := by
  refine ⟨div_lt_div_of_pos_right hqR hFb, by norm_num, by norm_num⟩

theorem amw1_A11 (x R : ℝ) (hR : 0 ≤ R) :
    (sqrt (1 + 4 * x ^ 2) - 1) / 2 = R ↔ x ^ 2 = R * (1 + R) := by
  constructor
  · intro h
    have hs : sqrt (1 + 4 * x ^ 2) = 2 * R + 1 := by linarith
    have h2 : sqrt (1 + 4 * x ^ 2) ^ 2 = 1 + 4 * x ^ 2 := sq_sqrt (by positivity)
    rw [hs] at h2
    nlinarith [h2]
  · intro h
    have e : 1 + 4 * x ^ 2 = (2 * R + 1) ^ 2 := by rw [h]; ring
    rw [e, sqrt_sq (by linarith)]
    ring

theorem amw1_A12 (a0 G Mb x xb r : ℝ) (hG : 0 < G) (hxb : 0 < xb) (hr : 0 < r)
    (hr2 : r ^ 2 * a0 = x ^ 2 * (G * Mb)) :
    (Mb + Mb * (x ^ 2 / xb ^ 2 - 1)) / (π * r ^ 2) = a0 / (π * G * xb ^ 2) := by
  have hxb2 : xb ^ 2 ≠ 0 := (pow_pos hxb 2).ne'
  rw [div_eq_div_iff (mul_pos pi_pos (pow_pos hr 2)).ne' (mul_pos (mul_pos pi_pos hG) (pow_pos hxb 2)).ne']
  have e1 : (Mb + Mb * (x ^ 2 / xb ^ 2 - 1)) * (π * G * xb ^ 2)
      = π * (x ^ 2 * (G * Mb)) * (xb ^ 2 / xb ^ 2) := by ring
  rw [e1, div_self hxb2, mul_one, ← hr2]
  ring

theorem amw1_A13 (Y R : ℝ) (hR : 0 < R) :
    (1 + Y) / (1 + R) - 1 = (Y - R) / (1 + R) := by
  have h : (1 + R) ≠ 0 := (by linarith : (0:ℝ) < 1 + R).ne'
  calc (1 + Y) / (1 + R) - 1 = (1 + Y) / (1 + R) - (1 + R) / (1 + R) := by rw [div_self h]
    _ = (Y - R) / (1 + R) := by ring
