/-
QSG2 mutation twin (2026-11-20): each theorem is a false variant of the same-numbered theorem in QSG2.lean (one factor,
sign, exponent or inequality changed) with the certificate's proof kept, and each MUST FAIL to compile.
kappa = 1/2 FITTED; not theory closed.
-/
import Mathlib

open Real

-- M1: the log10 growth term is divided by ln 10, not multiplied
theorem qsg2_M1 (Ms D lam dt tE : ℝ) (hMs : 0 < Ms) :
    logb 10 (Ms * exp (D * lam * dt / tE)) = logb 10 Ms + D * lam * dt / tE * log 10 := by
  unfold logb
  rw [log_mul hMs.ne' (exp_pos _).ne', log_exp]
  ring

-- M2: the MET rule with the mass ratio inverted
theorem qsg2_M2 (Mt Ms D dt tE : ℝ) (hMt : 0 < Mt) (hMs : 0 < Ms) (htE : 0 < tE) :
    Mt ≤ Ms * exp (D * dt / tE) ↔ tE * log (Ms / Mt) ≤ D * dt := by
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

-- M3: the reached mass does not fall with a larger duty cycle or a longer growth time
theorem qsg2_M3 (Ms D1 D2 dt1 dt2 tE : ℝ) (hMs : 0 ≤ Ms) (hD1 : 0 ≤ D1) (hD : D1 ≤ D2)
    (hdt1 : 0 ≤ dt1) (hdt : dt1 ≤ dt2) (htE : 0 < tE) :
    Ms * exp (D2 * dt2 / tE) ≤ Ms * exp (D1 * dt1 / tE) := by
  apply mul_le_mul_of_nonneg_left _ hMs
  rw [exp_le_exp]
  apply div_le_div_of_nonneg_right _ htE.le
  exact mul_le_mul hD hdt hdt1 (le_trans hD1 hD)

-- M4: the POLY bracket is positive below the cutoff, not above it
theorem qsg2_M4 (k mu a : ℝ) (hk : 0 ≤ k) (hmu : 0 < mu) (ha : 0 < a) :
    (0 < 1 - (k / (mu * a)) ^ 2 ↔ mu * a < k) ∧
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

-- M5: the POLY bracket does not rise with k
theorem qsg2_M5 (k1 k2 mu1 mu2 a : ℝ) (hk1 : 0 ≤ k1) (hk : k1 < k2) (hm1 : 0 < mu1)
    (hm : mu1 < mu2) (ha : 0 < a) :
    1 - (k1 / (mu1 * a)) ^ 2 < 1 - (k2 / (mu1 * a)) ^ 2 ∧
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

-- M6: the TPA1 bracket at k = k_c is 1/2, not 1
theorem qsg2_M6 (k k1 k2 mu a : ℝ) (_hk : 0 ≤ k) (hmu : 0 < mu) (ha : 0 < a) (hk1 : 0 ≤ k1)
    (hk12 : k1 < k2) :
    0 < 1 / (1 + (k / (mu * a)) ^ 2) ∧ 1 / (1 + (k / (mu * a)) ^ 2) ≤ 1 ∧
    (1 / (1 + (k / (mu * a)) ^ 2) = 1 ↔ k = 0) ∧
    1 / (1 + ((mu * a) / (mu * a)) ^ 2) = 1 ∧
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

-- M7: a colder clock does not cut more in the TPA1 bracket
theorem qsg2_M7 (k mu1 mu2 a : ℝ) (hk : 0 < k) (hm1 : 0 < mu1) (hm : mu1 < mu2) (ha : 0 < a) :
    1 / (1 + (k / (mu2 * a)) ^ 2) < 1 / (1 + (k / (mu1 * a)) ^ 2) := by
  have hc1 : 0 < mu1 * a := mul_pos hm1 ha
  have hc2 : 0 < mu2 * a := mul_pos (by linarith) ha
  have hlt : mu1 * a < mu2 * a := by nlinarith
  have h1 : k / (mu2 * a) < k / (mu1 * a) := div_lt_div_of_pos_left hk hc1 hlt
  have h0 : 0 < k / (mu2 * a) := div_pos hk hc2
  apply one_div_lt_one_div_of_lt (by positivity)
  nlinarith

-- M8: POLY never cuts less than TPA1; the reverse ordering is false
theorem qsg2_M8 (q : ℝ) : 1 / (1 + q ^ 2) ≤ 1 - q ^ 2 := by
  have hpos : 0 < 1 + q ^ 2 := by positivity
  rw [le_div_iff₀ hpos]
  nlinarith [sq_nonneg (q ^ 2)]

-- M9: the TPA1 deficit is bounded by q^2, not by q^4
theorem qsg2_M9 (q : ℝ) :
    0 ≤ 1 - 1 / (1 + q ^ 2) ∧ 1 - 1 / (1 + q ^ 2) ≤ q ^ 4 ∧ |(1 - q ^ 2) - 1| = q ^ 2 := by
  have hpos : 0 < 1 + q ^ 2 := by positivity
  have hle : 1 / (1 + q ^ 2) ≤ 1 := by rw [div_le_one hpos]; nlinarith [sq_nonneg q]
  refine ⟨by linarith, ?_, ?_⟩
  · have h1 : 1 - q ^ 2 ≤ 1 / (1 + q ^ 2) := by
      rw [le_div_iff₀ hpos]; nlinarith [sq_nonneg (q ^ 2)]
    linarith
  · rw [show (1 - q ^ 2) - 1 = -(q ^ 2) by ring, abs_neg, abs_of_nonneg (sq_nonneg q)]

-- M10: the inversion exponent is 3/2 then 2/3, not 3/2 twice
theorem qsg2_M10 (A M T : ℝ) (hA : 0 < A) (hM : 0 < M) (hT : 0 < T) :
    A * ((T / A) ^ ((3 : ℝ) / 2)) ^ ((3 : ℝ) / 2) = T ∧
    ((A * M ^ ((2 : ℝ) / 3)) / A) ^ ((3 : ℝ) / 2) = M := by
  have hA' : A ≠ 0 := hA.ne'
  have e1 : (3 : ℝ) / 2 * (2 / 3) = 1 := by norm_num
  have e2 : (2 : ℝ) / 3 * (3 / 2) = 1 := by norm_num
  constructor
  · rw [← rpow_mul (div_pos hT hA).le, e1, rpow_one]
    field_simp
  · rw [mul_div_cancel_left₀ _ hA', ← rpow_mul hM.le, e2, rpow_one]

-- M11: the factor 3 from r^3 = 3 M / (4 pi Delta rho) dropped
theorem qsg2_M11 (T M r mu mp G kB Delta rho : ℝ) (hM : 0 < M)
    (h1 : r ^ 3 * (4 * π * Delta * rho) = 3 * M) (h2 : T * (2 * kB * r) = mu * mp * G * M) :
    (2 * kB) ^ 3 * T ^ 3 = (mu * mp * G) ^ 3 * M ^ 2 * (4 * π * Delta * rho) := by
  have h3 : (T * (2 * kB * r)) ^ 3 = (mu * mp * G * M) ^ 3 := by rw [h2]
  have h4 : M * (3 * (2 * kB) ^ 3 * T ^ 3) =
      M * ((mu * mp * G) ^ 3 * M ^ 2 * (4 * π * Delta * rho)) := by
    linear_combination (-(2 * kB) ^ 3 * T ^ 3) * h1 + (4 * π * Delta * rho) * h3
  exact mul_left_cancel₀ hM.ne' h4

-- M12: g_N(r_B) / a0 is (r_M / r_B)^2, not (r_B / r_M)^2
theorem qsg2_M12 (G M a0 cs : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (hc : 0 < cs) :
    (G * M / (G * M / cs ^ 2) ^ 2) / a0 = ((G * M / cs ^ 2) / sqrt (G * M / a0)) ^ 2 := by
  have hs : sqrt (G * M / a0) ^ 2 = G * M / a0 := sq_sqrt (by positivity)
  rw [div_pow, div_pow, hs]
  have hG' : G ≠ 0 := hG.ne'
  have hM' : M ≠ 0 := hM.ne'
  have ha' : a0 ≠ 0 := ha.ne'
  have hc' : cs ≠ 0 := hc.ne'
  field_simp

-- M13: r_B < r_M needs G M a0 < c_s^4, not the reverse
theorem qsg2_M13 (G M a0 cs : ℝ) (hG : 0 < G) (hM : 0 < M) (ha : 0 < a0) (hc : 0 < cs) :
    (G * M / cs ^ 2 < sqrt (G * M / a0) ↔ cs ^ 4 < G * M * a0) ∧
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

-- M14: sigma^4 = G M_b a0 / 4, not / 2
theorem qsg2_M14 (G Mb a0 s Mtot ob oc : ℝ) (hG : 0 ≤ G) (hMb : 0 ≤ Mb) (ha : 0 ≤ a0)
    (hob : 0 < ob) (hoc : 0 ≤ oc) (h : s ^ 2 = (1 / 2) * sqrt (G * Mb * a0)) :
    s ^ 4 = G * Mb * a0 / 2 ∧ Mtot / (1 + oc / ob) = Mtot * ob / (ob + oc) := by
  have hs : sqrt (G * Mb * a0) ^ 2 = G * Mb * a0 := sq_sqrt (by positivity)
  constructor
  · rw [show s ^ 4 = (s ^ 2) ^ 2 by ring, h, mul_pow, hs]
    ring
  · have hob' : ob ≠ 0 := hob.ne'
    have hsum : ob + oc ≠ 0 := by linarith
    rw [div_eq_div_iff (by positivity) hsum]
    field_simp
