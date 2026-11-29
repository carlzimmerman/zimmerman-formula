/-
HSD2 mutation twin (2026-11-20): each theorem hsd2_Mk is a false variant of theorem hsd2_Tk in HSD2.lean (one factor,
sign, bound or inequality changed in its statement) with the certificate's proof kept, and each MUST FAIL to compile.
Algebra only: not physics, not any number's source, not any label. kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

theorem hsd2_M1 (Rc k T mu mp mH X sig2 : ℝ) (hmu : 0 < mu) (hmp : 0 < mp) (hX : 0 < X)
    (hsig : sig2 = k * T / (mu * mp)) :
    Rc * ((3 / 2) * sig2) * (mH / X) = 2 * Rc * k * T * mH / (2 * mu * mp * X) := by
  rw [hsig]
  field_simp

theorem hsd2_M2 (Rc mH X s l : ℝ) :
    Rc * ((3 / 2) * (l * s)) * (mH / X) = l ^ 2 * (Rc * ((3 / 2) * s) * (mH / X)) := by
  ring

theorem hsd2_M3 (Rc mH X s1 s2 : ℝ) (hRc : 0 ≤ Rc) (hmH : 0 ≤ mH) (hX : 0 < X) (h : s1 ≤ s2) :
    Rc * ((3 / 2) * s2) * (mH / X) ≤ Rc * ((3 / 2) * s1) * (mH / X) := by
  have hq : 0 ≤ mH / X := div_nonneg hmH hX.le
  have h2 : Rc * ((3 / 2) * s1) ≤ Rc * ((3 / 2) * s2) := mul_le_mul_of_nonneg_left (by linarith) hRc
  exact mul_le_mul_of_nonneg_right h2 hq

theorem hsd2_M4 (Rc e1 mH X t : ℝ) (ht : 0 < t) :
    (Rc * e1 * (mH / X) / t) * t = 2 * (Rc * e1 * (mH / X)) := by
  field_simp

theorem hsd2_M5 (Eneed Eav emax : ℝ) (hE : 0 < Eav) :
    Eneed / Eav ≤ emax ↔ Eneed ≤ emax + Eav := by
  exact div_le_iff₀ hE

theorem hsd2_M6 (emin emax : ℝ) (h : emin < emax) : ¬ ∃ e : ℝ, emin ≤ e ∧ e ≤ emax := by
  rintro ⟨e, h1, h2⟩
  linarith

theorem hsd2_M7 (eps Rc kT B : ℝ) (hRc : 0 < Rc) (hkT : 0 < kT) :
    B < eps * (Rc * (3 / 2) * kT) ↔ B / (Rc * (5 / 2) * kT) < eps := by
  rw [div_lt_iff₀ (by positivity)]

theorem hsd2_M8 (emin emax ceil : ℝ) (h : ceil < emin) : ∀ e : ℝ, emin ≤ e → e ≤ emax → e < ceil := by
  intro e h1 _h2
  linarith

theorem hsd2_M9 (Rc eps : ℝ) (hR : 54095 / 10000 ≤ Rc) (he : 27795 / 100000 ≤ eps) :
    23 * ((41 / 100) / (Rc * (3 / 2) * 4)) < eps := by
  have hRp : 0 < Rc := by linarith
  have hd : 0 < Rc * (3 / 2) * 4 := by positivity
  rw [mul_div_assoc', div_lt_iff₀ hd]
  nlinarith [mul_le_mul he hR (by norm_num) (by linarith)]

theorem hsd2_M10 (V2 s c D : ℝ) (hV : V2 = 2 * s) (hs : 0 < s) (hD : 0 < D) :
    V2 * c / D = (2 * c / D) * s ∧ (V2 * c / D) / ((3 / 2) * s) = 2 * c / (3 * D) := by
  subst hV
  constructor
  · ring
  · field_simp
    ring

theorem hsd2_M11 :
    6590 / 1000 < 16 / (3 * (Real.log 5 - 4 / 5)) ∧ 16 / (3 * (Real.log 5 - 4 / 5)) < 6590 / 1000 := by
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

theorem hsd2_M12 (k T Y mu mp mH X Rc : ℝ) (hk : 0 < k) (hT : 0 < T) (hmu : 0 < mu) (hmp : 0 < mp)
    (hmH : 0 < mH) (hX : 0 < X) (hRc : 0 < Rc) :
    ((3 / 2) * k * T * (1 + Y)) / (Rc * ((3 / 2) * (k * T / (mu * mp))) * (mH / X))
      = (1 + Y) * mu * X * mH / (Rc * mp) := by
  field_simp

theorem hsd2_M13 (Rc r : ℝ) (hR1 : 54095 / 10000 ≤ Rc) (hR2 : Rc ≤ 54125 / 10000) (hr1 : 999 / 1000 ≤ r)
    (hr2 : r ≤ 1) :
    1835 / 10000 < (10813 / 10000) * (122 / 100) * (7547 / 10000) * r / Rc ∧
      (10813 / 10000) * (122 / 100) * (7547 / 10000) * r / Rc < 1838 / 10000 := by
  have hRp : 0 < Rc := by linarith
  constructor
  · rw [lt_div_iff₀ hRp]
    nlinarith
  · rw [div_lt_iff₀ hRp]
    nlinarith

theorem hsd2_M14 (kB E : ℝ) (hk1 : 8617 / 100000000 ≤ kB) (hk2 : kB ≤ 8618 / 100000000) (hE1 : 186 / 10 ≤ E)
    (hE2 : E ≤ 598 / 10) :
    167 / 10 < E / ((3 / 2) * kB * 8000 * (10813 / 10000)) ∧
      E / ((3 / 2) * kB * 8000 * (10813 / 10000)) < 535 / 10 := by
  have hd : 0 < (3 / 2) * kB * 8000 * (10813 / 10000) := by
    have : 0 < kB := by linarith
    positivity
  constructor
  · rw [lt_div_iff₀ hd]
    nlinarith
  · rw [div_lt_iff₀ hd]
    nlinarith

theorem hsd2_M15 (a l G : ℝ) (hl : 0 ≤ l) :
    Real.sqrt (l * a) ^ 3 / G = Real.sqrt l ^ 2 * (Real.sqrt a ^ 3 / G) := by
  rw [Real.sqrt_mul hl a]
  ring

theorem hsd2_M16 (c T1 T2 G : ℝ) (hc : 0 ≤ c) (hT : T1 ≤ T2) (hG : 0 < G) :
    Real.sqrt (c * T2) ^ 3 / G ≤ Real.sqrt (c * T1) ^ 3 / G := by
  apply div_le_div_of_nonneg_right _ hG.le
  apply pow_le_pow_left₀ (Real.sqrt_nonneg _)
  exact Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left hT hc)

theorem hsd2_M17 (V g : ℝ) (hV : V ^ 4 = g) : (1 / 2) * Real.sqrt g = V ^ 2 / 4 := by
  rw [← hV, show V ^ 4 = (V ^ 2) ^ 2 by ring, Real.sqrt_sq (by positivity)]
  ring

theorem hsd2_M18 (s sl : ℝ) (hs : 0 ≤ s) (hsl : 0 ≤ sl) :
    (3 / 2) * max (s - sl) 0 ≤ (3 / 2) * sl ∧ (s ≤ sl → (3 / 2) * max (s - sl) 0 = 0) := by
  constructor
  · have h : max (s - sl) 0 ≤ s := max_le (by linarith) hs
    linarith
  · intro h
    rw [max_eq_right (by linarith)]
    ring

theorem hsd2_M19 (e f : ℝ) (he : 0 ≤ e) (hf0 : 0 < f) (hf1 : f ≤ 1) : e / f ≤ e := by
  rw [le_div_iff₀ hf0]
  nlinarith

theorem hsd2_M20 (M0 D dt tE : ℝ) (hM : 0 < M0) :
    Real.log (M0 * Real.exp (D * dt / tE)) = Real.log M0 - D * dt / tE := by
  rw [Real.log_mul hM.ne' (Real.exp_pos _).ne', Real.log_exp]

theorem hsd2_M21 (M0 Mt x : ℝ) : Mt ≤ M0 * Real.exp x ↔ Mt * Real.exp x ≤ M0 := by
  have hpos := Real.exp_pos x
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ hpos]

theorem hsd2_M22 (M0 D1 D2 dt tE : ℝ) (hM : 0 ≤ M0) (hdt : 0 ≤ dt) (htE : 0 < tE) (hD : D2 ≤ D1) :
    M0 * Real.exp (D1 * dt / tE) ≤ M0 * Real.exp (D2 * dt / tE) := by
  apply mul_le_mul_of_nonneg_left _ hM
  apply Real.exp_le_exp.mpr
  apply div_le_div_of_nonneg_right _ htE.le
  exact mul_le_mul_of_nonneg_right hD hdt

theorem hsd2_M23 (lm0 dt tE ln10 : ℝ) :
    (lm0 + 1 * dt / tE / ln10) - lm0 = 3 * ((lm0 + (1 / 2) * dt / tE / ln10) - lm0) := by
  ring

theorem hsd2_M24 (tS : ℝ) : tS * (1 / 10) / (1 - 1 / 10) = tS / 10 := by
  ring

theorem hsd2_M25 (n F : ℝ) (hn : n ≤ 5983 / 1000) (hF : F ≤ 441 / 1000) :
    (10000 : ℝ) * n < 50000 ∧ F < 1 / 2 := by
  constructor
  · linarith
  · linarith

theorem hsd2_M26 (eps q : ℝ) (he0 : 0 ≤ eps) (he1 : eps ≤ 1) (_hq0 : 0 ≤ q) (hq : q ≤ 19) :
    eps * q < 188 / 10 := by
  nlinarith

theorem hsd2_M27 (rh n : ℝ) (hr0 : 1 / 10 ≤ rh) (hr : rh ≤ 112 / 100) (hn0 : 0 ≤ n) (hn : n ≤ 16 / 1000) :
    rh + n / (1 / 10000) ≤ 10 ∧ 1 / 10 ≤ rh + n / (1 / 10000000000) := by
  have e1 : n / (1 / 10000) = 10000 * n := by ring
  have e2 : n / (1 / 10000000000) = 10000000000 * n := by ring
  rw [e1, e2]
  constructor
  · linarith
  · linarith

theorem hsd2_M28 (rh n : ℝ) (hr : 0 ≤ rh) (hn : 15 / 100000 ≤ n) : 10 < rh + n / (1 / 10000) := by
  have e1 : n / (1 / 10000) = 10000 * n := by ring
  rw [e1]
  linarith

theorem hsd2_M29 (B : ℝ) (hB : 1000000 ≤ B) : max 1 (B / 100000) = 100 * max 1 (B / 1000000) := by
  have h1 : (1 : ℝ) ≤ B / 1000000 := by rw [le_div_iff₀ (by norm_num)]; linarith
  have h2 : (1 : ℝ) ≤ B / 100000 := by rw [le_div_iff₀ (by norm_num)]; linarith
  rw [max_eq_right h1, max_eq_right h2]
  ring

theorem hsd2_M30 (E E1 Dp m : ℝ) (hE : 0 ≤ E) (hE1 : 0 < E1) (hD : Dp ≤ 1) (hm : 1 ≤ m) :
    E / (E1 * Dp * m) ≤ E / E1 := by
  apply div_le_div_of_nonneg_left hE hE1
  have hDm : 1 ≤ Dp * m := by nlinarith
  nlinarith

theorem hsd2_M31 (Rc Dp : ℝ) (hR1 : 54095 / 10000 ≤ Rc) (hR2 : Rc ≤ 54125 / 10000) (hD1 : 6588 / 1000 < Dp)
    (hD2 : Dp < 6590 / 1000) :
    205 / 10000 < 44 / 10 / (Rc * Dp * 6) ∧ 44 / 10 / (Rc * Dp * 6) < 205 / 10000 := by
  have hRp : 0 < Rc := by linarith
  have hDp : 0 < Dp := by linarith
  have hd : 0 < Rc * Dp * 6 := by positivity
  constructor
  · rw [lt_div_iff₀ hd]
    nlinarith [mul_le_mul hR2 hD2.le hDp.le (by norm_num)]
  · rw [div_lt_iff₀ hd]
    nlinarith [mul_le_mul hR1 hD1.le (by norm_num) hRp.le]

theorem hsd2_M32 (aeq z1 z2 : ℝ) (ha : 0 < aeq) (hz1 : 0 ≤ z1) (hz : z2 ≤ z1) :
    1 + 3 / 2 / (1 + z2) / aeq ≤ 1 + 3 / 2 / (1 + z1) / aeq := by
  have h1 : 3 / 2 / (1 + z2) ≤ 3 / 2 / (1 + z1) :=
    div_le_div_of_nonneg_left (by norm_num) (by linarith) (by linarith)
  have h2 : 3 / 2 / (1 + z2) / aeq ≤ 3 / 2 / (1 + z1) / aeq := div_le_div_of_nonneg_right h1 ha.le
  linarith

theorem hsd2_M33 (A P emax : ℝ) (hP : 0 < P) (hA : 278 / 10000000 * P ≤ A) (hm : emax ≤ 1) :
    emax < A / (P / 10000) := by
  rw [lt_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right hm hP.le]

theorem hsd2_M34 (a1 a2 b1 b2 e : ℝ) :
    (max a1 a2 ≤ e ∧ e ≤ max b1 b2) ↔ ((a1 ≤ e ∧ e ≤ b1) ∧ (a2 ≤ e ∧ e ≤ b2)) := by
  simp only [max_le_iff, le_min_iff]
  tauto

theorem hsd2_M35 (L e P t : ℝ) (hL : 0 ≤ L) (hP : 0 < P) (_ht : 0 < t) : (L + e / t) / P ≤ e / (P * t) := by
  rw [mul_comm P t, ← div_div]
  exact div_le_div_of_nonneg_right (by linarith) hP.le
