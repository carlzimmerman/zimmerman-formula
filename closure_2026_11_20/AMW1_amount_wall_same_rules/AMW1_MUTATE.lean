/-
AMW1 mutation twin (2026-11-20): each theorem is a false variant of the matching theorem in AMW1.lean (one factor, sign
or inequality changed) with the same proof, and must FAIL. Certifies nothing.
kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

open Real

-- M1: C / B is not 2 R Fc / Fb
theorem amw1_M1 (Bi Fb Fc R : ℝ) (hBi : 0 < Bi) (hFb : 0 < Fb) :
    (Fc * R * Bi) / (Fb * Bi) = 2 * R * Fc / Fb := by
  rw [div_eq_div_iff (mul_pos hFb hBi).ne' hFb.ne']
  ring

-- M2: F_out is not 1 + R / Y
theorem amw1_M2 (R Fb Fc Y : ℝ) (hR : 0 < R) (hFb : 0 < Fb) (hFc : Fc = 1) (hY : Y * Fb = R * Fc) :
    1 - Fb = 1 + R / Y := by
  subst hFc
  have hYpos : 0 < Y := by nlinarith
  have h : R / Y = Fb := by
    rw [div_eq_iff hYpos.ne']
    linear_combination -hY
  rw [h]

-- M3: F_out does not decrease with Y
theorem amw1_M3 (R R' Y Y1 Y2 : ℝ) (hR : 0 < R) (h1 : 0 < Y1) (h12 : Y1 < Y2) (hY : 0 < Y) (hRR : R < R') :
    1 - R / Y1 > 1 - R / Y2 ∧ 1 - R' / Y < 1 - R / Y := by
  constructor
  · have : R / Y2 < R / Y1 := div_lt_div_of_pos_left hR h1 h12
    linarith
  · have : R / Y < R' / Y := div_lt_div_of_pos_right hRR hY
    linarith

-- M4: the derivative of 1 - R / Y is not -R / Y^2
theorem amw1_M4 (R Y : ℝ) (hY : Y ≠ 0) :
    HasDerivAt (fun y : ℝ => 1 - R / y) (-R / Y ^ 2) Y := by
  have h1 : HasDerivAt (fun y : ℝ => R * y⁻¹) (R * -(Y ^ 2)⁻¹) Y := (hasDerivAt_inv hY).const_mul R
  have h2 : HasDerivAt (fun y : ℝ => 1 - R * y⁻¹) (0 - R * -(Y ^ 2)⁻¹) Y :=
    (hasDerivAt_const Y (1 : ℝ)).sub h1
  have e : (fun y : ℝ => 1 - R / y) = fun y => 1 - R * y⁻¹ := by
    funext y
    rw [div_eq_mul_inv]
  rw [e]
  exact h2.congr_deriv (by ring)

-- M5: Q is not f / F_out
theorem amw1_M5 (f R Y L : ℝ) (hf : 0 < f) (hR : 0 < R) (hY : 0 < Y) (hL : 0 < L) :
    f * Y / R = f / (1 - R / Y) ∧ (f * Y / R ≤ L ↔ Y ≤ L * R / f) ∧
      (f * Y / R ≤ L ↔ f / L ≤ R / Y) := by
  refine ⟨?_, ?_, ?_⟩
  · have e : 1 - (1 - R / Y) = R / Y := by ring
    rw [e, div_div_eq_mul_div]
  · rw [div_le_iff₀ hR, le_div_iff₀ hf]
    constructor <;> intro h <;> linarith
  · rw [div_le_iff₀ hR, div_le_div_iff₀ hL hY]
    constructor <;> intro h <;> linarith

-- M6: with the order of the needs reversed, LCDM ALLOWED does not give form B ALLOWED
theorem amw1_M6 (f R YB YL L : ℝ) (hf : 0 ≤ f) (hR : 0 < R) (hBL : YL ≤ YB) (hL : f * YL / R ≤ L) :
    f * YB / R ≤ L := by
  rw [div_le_iff₀ hR] at hL ⊢
  have := mul_le_mul_of_nonneg_left hBL hf
  linarith

-- M7: the census CAN allow form B's (smaller) need and refuse LCDM's
theorem amw1_M7 (f R YB YL L : ℝ) (hf : 0 ≤ f) (hR : 0 < R) (hBL : YB ≤ YL) :
    ¬ (f * YB / R ≤ L ∧ L < f * YL / R) := by
  rintro ⟨h1, h2⟩
  rw [div_le_iff₀ hR] at h1
  rw [lt_div_iff₀ hR] at h2
  have := mul_le_mul_of_nonneg_left hBL hf
  linarith

-- M8: lost baryons are not f (Y + R) / R
theorem amw1_M8 (Q f Y R ficm fgr : ℝ) (hR : 0 < R) (hQ : Q = f * Y / R) :
    (Q ≤ 1 - (ficm + fgr) ↔ Q + ficm + fgr ≤ 1) ∧ Q - f = f * (Y + R) / R := by
  constructor
  · constructor <;> intro h <;> linarith
  · rw [hQ]
    have h1 : f * R / R = f := by rw [mul_div_assoc, div_self hR.ne', mul_one]
    have h2 : f * (Y - R) / R = f * Y / R - f * R / R := by ring
    rw [h2, h1]

-- M9: SHORT is not Q_A < L
theorem amw1_M9 (q f L Y : ℝ) (hq : 0 < q) (hf : 0 < f) (_hL : 0 < L) :
    q / (f / L) < Y ↔ f * Y / q < L := by
  rw [div_div_eq_mul_div, div_lt_iff₀ hf, lt_div_iff₀ hq]
  constructor <;> intro h <;> linarith

-- M10: q < R does not give q / Fb > R / Fb
theorem amw1_M10 (q R Fb : ℝ) (hFb : 0 < Fb) (hqR : q < R) :
    R / Fb < q / Fb ∧ (1.727 : ℝ) < 5.41 ∧ (3 : ℝ) < 5.41 / 1.727 := by
  refine ⟨div_lt_div_of_pos_right hqR hFb, by norm_num, by norm_num⟩

-- M11: X(x) = R is not x^2 = R (2 + R)
theorem amw1_M11 (x R : ℝ) (hR : 0 ≤ R) :
    (sqrt (1 + 4 * x ^ 2) - 1) / 2 = R ↔ x ^ 2 = R * (2 + R) := by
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

-- M12: the column is not a0 / (2 pi G xb^2)
theorem amw1_M12 (a0 G Mb x xb r : ℝ) (hG : 0 < G) (hxb : 0 < xb) (hr : 0 < r)
    (hr2 : r ^ 2 * a0 = x ^ 2 * (G * Mb)) :
    (Mb + Mb * (x ^ 2 / xb ^ 2 - 1)) / (π * r ^ 2) = a0 / (2 * π * G * xb ^ 2) := by
  have hxb2 : xb ^ 2 ≠ 0 := (pow_pos hxb 2).ne'
  rw [div_eq_div_iff (mul_pos pi_pos (pow_pos hr 2)).ne' (mul_pos (mul_pos pi_pos hG) (pow_pos hxb 2)).ne']
  have e1 : (Mb + Mb * (x ^ 2 / xb ^ 2 - 1)) * (π * G * xb ^ 2)
      = π * (x ^ 2 * (G * Mb)) * (xb ^ 2 / xb ^ 2) := by ring
  rw [e1, div_self hxb2, mul_one, ← hr2]
  ring

-- M13: the L3 need is not (Y + R) / (1 + R)
theorem amw1_M13 (Y R : ℝ) (hR : 0 < R) :
    (1 + Y) / (1 + R) - 1 = (Y + R) / (1 + R) := by
  have h : (1 + R) ≠ 0 := (by linarith : (0:ℝ) < 1 + R).ne'
  calc (1 + Y) / (1 + R) - 1 = (1 + Y) / (1 + R) - (1 + R) / (1 + R) := by rw [div_self h]
    _ = (Y + R) / (1 + R) := by ring
